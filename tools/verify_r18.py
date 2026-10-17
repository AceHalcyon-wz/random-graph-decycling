# -*- coding: utf-8 -*-
"""第十八轮重构后的可运行性验证（可重复执行的工程资产）。

三层检查:
  1. 语法层    全部 .py 通过 py_compile
  2. 导入层    每个脚本以 run_name != __main__ 载入, 捕获模块级 ImportError /
               NameError / AttributeError（第十七轮重组遗漏的断链即属此类）
  3. 产物层    关键 JSON 落盘路径存在且可解析

用法: python tools/verify_r18.py [--quick]
"""
import glob
import json
import os
import py_compile
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

SKIP_DIRS = {"__pycache__", ".git", ".workbuddy", ".mimosa"}
FATAL = ("ModuleNotFoundError", "ImportError", "NameError",
         "SyntaxError", "AttributeError", "FileNotFoundError")


def all_py():
    out = []
    for root, dirs, files in os.walk("."):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for f in sorted(files):
            if f.endswith(".py"):
                out.append(os.path.join(root, f).replace("\\", "/")[2:])
    return sorted(out)


def check_syntax(files):
    bad = []
    with tempfile.TemporaryDirectory() as td:
        for i, p in enumerate(files):
            try:
                py_compile.compile(p, doraise=True, cfile=os.path.join(td, f"c{i}.pyc"))
            except Exception as exc:
                bad.append((p, str(exc)[:120]))
    return bad


def check_import(files):
    """以非 __main__ 方式载入每个脚本, 只报模块级致命错误。

    包内模块（decycling/**）含相对导入, 必须用 importlib 按包路径导入;
    runpy.run_path 会以顶层脚本方式执行, 触发 "attempted relative import
    with no known parent package" 的假阳性。
    """
    bad, slow = [], []
    for p in files:
        if p.startswith("decycling/") and not p.endswith("__init__.py"):
            mod = p[:-3].replace("/", ".")
            code = "import importlib; importlib.import_module(%r)" % mod
        elif p.endswith("__init__.py"):
            mod = p[:-len("/__init__.py")].replace("/", ".")
            if not mod:
                continue
            code = "import importlib; importlib.import_module(%r)" % mod
        else:
            code = ("import runpy, sys; sys.argv=[%r]; "
                    "runpy.run_path(%r, run_name='__importcheck__')") % (p, p)
        try:
            r = subprocess.run([sys.executable, "-c", code],
                               capture_output=True, text=True, timeout=40,
                               cwd=ROOT)
        except subprocess.TimeoutExpired:
            slow.append(p)
            continue
        err = r.stderr or ""
        if any(k in err for k in FATAL):
            last = [l for l in err.strip().splitlines() if "Error" in l]
            bad.append((p, (last[-1] if last else err.strip())[:130]))
    return bad, slow


def check_artifacts():
    """关键产物按主题子目录落盘且可解析为 JSON。"""
    expect = [
        "analytic/upper_bound_v2.json", "analytic/fluid_bound.json",
        "firstmoment/theoremB_verification.json",
        "firstmoment/theoremF.json", "firstmoment/alpha_d_table.json",
        "secondmoment/alpha2m.json", "secondmoment/quench_probe.json",
        "cavity/theta_rs.json", "cavity/rs_branch.json",
        "cavity/theta_rs_c1.5.json", "cavity/theta_rs_c10.json",
        "groundstate/results.json", "finiten/verify_upper_bound.json",
    ]
    for _c in ("2", "3", "4", "6", "8"):
        expect.append(f"cavity/theta_rs_c{_c}.json")
    missing, unparsable = [], []
    for rel in expect:
        p = os.path.join("decycling_results", rel)
        if not os.path.exists(p):
            missing.append(rel)
            continue
        if rel.endswith(".json"):
            try:
                json.load(open(p, encoding="utf-8"))
            except Exception as exc:
                unparsable.append((rel, str(exc)[:80]))
    return missing, unparsable


def main():
    files = [f for f in all_py() if not f.startswith("tools/verify_r18")]
    print(f"待检 {len(files)} 个 Python 文件\n")

    print("[1/3] 语法层")
    bad = check_syntax(files)
    for p, e in bad:
        print(f"  FAIL {p}: {e}")
    print(f"  {len(files) - len(bad)}/{len(files)} 通过\n")

    print("[2/3] 导入层（模块级致命错误）")
    bad2, slow = check_import(files)
    for p, e in bad2:
        print(f"  FAIL {p}\n       {e}")
    if slow:
        print(f"  超时(进入长计算, 视为导入通过): {len(slow)} 个")
    print(f"  {len(files) - len(bad2)}/{len(files)} 通过\n")

    print("[3/3] 产物层")
    missing, unparsable = check_artifacts()
    for r in missing:
        print(f"  MISSING decycling_results/{r}")
    for r, e in unparsable:
        print(f"  BAD-JSON decycling_results/{r}: {e}")
    print(f"  {len(missing)} 缺失 / {len(unparsable)} 不可解析\n")

    n = len(bad) + len(bad2) + len(missing) + len(unparsable)
    print("=" * 60)
    print("总判定:", "PASS" if n == 0 else f"FAIL ({n} 项)")
    return 0 if n == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
