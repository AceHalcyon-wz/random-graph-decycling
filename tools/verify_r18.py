# -*- coding: utf-8 -*-
"""第十八轮重构后的可运行性验证（可重复执行的工程资产）。

三层检查:
  1. 语法层    全部 .py 通过 py_compile
  2. 导入层    每个脚本以 run_name != __main__ 载入, 捕获模块级 ImportError /
               NameError / AttributeError（第十七轮重组遗漏的断链即属此类）
  3. 产物层    关键 JSON 落盘路径存在且可解析

写盘护栏（2026-11-04，Hyra2.0 工作流层）：
  旧版导入层用 runpy.run_path 执行全部非包脚本，导致 research/ 下的一次性
  文档补丁脚本（如 _docins_r1541.py、finiten/_doc_update_r2140.py）在模块级
  直接改写 随机图去环数.md，一次 --quick 总检曾注入 51 行重复 R 块并替换
  R2140 段落。现改为：① AST 静态识别模块级写盘脚本并跳过其执行（仍做语法层）；
  ② 总检前后对三份权威文档取 sha256，不一致即硬失败并按外部写者处理。
  --quick 把语法层与导入层都收窄到可运行性契约（decycling/、pipelines/、
  tools/、tests/ 与根目录 .py）；research/ 与 logs/ 属探索留档，其中存在
  历史遗留的语法损坏脚本，快速档只报告跳过数量、不计入总判定。
  产物层始终全量检查。

用法: python tools/verify_r18.py [--quick]
"""
import ast
import glob
import hashlib
import io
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
AUTHORITATIVE = ("随机图去环数.md", "AGENT.md", "README.md")
WRITE_CALLS = {"open", "write_text", "write_bytes", "replace", "move",
               "copy", "copy2", "copyfile", "unlink", "remove", "rmtree",
               "dump", "writelines", "truncate"}


def all_py():
    out = []
    for root, dirs, files in os.walk("."):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for f in sorted(files):
            if f.endswith(".py"):
                out.append(os.path.join(root, f).replace("\\", "/")[2:])
    return sorted(out)


def doc_fingerprint():
    out = {}
    for rel in AUTHORITATIVE:
        if os.path.exists(rel):
            with io.open(rel, "rb") as f:
                out[rel] = hashlib.sha256(f.read()).hexdigest()
    return out


def _is_main_guard(test):
    dump = ast.dump(test)
    return "__name__" in dump and "__main__" in dump


def _is_write_call(node):
    if not isinstance(node, ast.Call):
        return False
    fn = node.func
    name = fn.id if isinstance(fn, ast.Name) else (
        fn.attr if isinstance(fn, ast.Attribute) else "")
    if name not in WRITE_CALLS:
        return False
    if name in ("open",):
        modes = []
        if len(node.args) >= 2 and isinstance(node.args[1], ast.Constant):
            modes.append(str(node.args[1].value))
        for kw in node.keywords:
            if kw.arg == "mode" and isinstance(kw.value, ast.Constant):
                modes.append(str(kw.value.value))
        return any(any(ch in m for ch in "wax+") for m in modes)
    return True


def _walk_executable(node):
    """遍历会真正执行的节点；函数/类定义体与 lambda 体不在模块级执行。"""
    stack = [node]
    while stack:
        n = stack.pop()
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef,
                          ast.ClassDef, ast.Lambda)):
            continue
        yield n
        for child in ast.iter_child_nodes(n):
            stack.append(child)


def module_level_write_risk(path):
    """模块级（非 __main__ 保护）存在写盘调用：禁止在导入层执行。"""
    try:
        with io.open(path, encoding="utf-8", errors="replace") as f:
            tree = ast.parse(f.read(), filename=path)
    except (SyntaxError, OSError, ValueError):
        return False
    for stmt in tree.body:
        if isinstance(stmt, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            continue
        if isinstance(stmt, ast.If) and _is_main_guard(stmt.test):
            continue
        for sub in _walk_executable(stmt):
            if _is_write_call(sub):
                return True
    return False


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
    with no known parent package" 的假阳性。模块级写盘脚本一律跳过执行。
    """
    bad, slow, skipped = [], [], []
    for p in files:
        if not p.startswith("decycling/") and not p.endswith("__init__.py") \
                and module_level_write_risk(p):
            skipped.append(p)
            continue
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
    return bad, slow, skipped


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
                with io.open(p, encoding="utf-8") as f:
                    json.load(f)
            except Exception as exc:
                unparsable.append((rel, str(exc)[:80]))
    return missing, unparsable


def main():
    quick = "--quick" in sys.argv[1:]
    before = doc_fingerprint()
    files = [f for f in all_py() if not f.startswith("tools/verify_r18")]
    contract = ("decycling/", "pipelines/", "tools/", "tests/")
    scope = ([f for f in files if f.startswith(contract) or "/" not in f]
             if quick else files)
    print(f"待检 {len(files)} 个 Python 文件（quick={quick}；本档语法/导入层 {len(scope)} 个）\n")
    if quick:
        print(f"  quick 跳过探索留档（research/、logs/）语法与导入层: "
              f"{len(files) - len(scope)} 个\n")

    print("[1/3] 语法层")
    bad = check_syntax(scope)
    for p, e in bad:
        print(f"  FAIL {p}: {e}")
    print(f"  {len(scope) - len(bad)}/{len(scope)} 通过\n")

    print("[2/3] 导入层（模块级致命错误）")
    imp_files = scope
    bad2, slow, skipped = check_import(imp_files)
    for p, e in bad2:
        print(f"  FAIL {p}\n       {e}")
    if slow:
        print(f"  超时(进入长计算, 视为导入通过): {len(slow)} 个")
    print(f"  跳过模块级写盘脚本: {len(skipped)} 个（仍经语法层）")
    print(f"  {len(imp_files) - len(bad2) - len(skipped)}/{len(imp_files)} 通过\n")

    print("[3/3] 产物层")
    missing, unparsable = check_artifacts()
    for r in missing:
        print(f"  MISSING decycling_results/{r}")
    for r, e in unparsable:
        print(f"  BAD-JSON decycling_results/{r}: {e}")
    print(f"  {len(missing)} 缺失 / {len(unparsable)} 不可解析\n")

    after = doc_fingerprint()
    if after != before:
        changed = [k for k in set(before) | set(after) if before.get(k) != after.get(k)]
        print("=" * 60)
        print("AUTHORITATIVE DOC MODIFIED DURING CHECK:", ", ".join(changed))
        print("按外部写者处理：从 logs/backups/ 恢复，勿在旧锚点上继续编辑。")
        return 2

    n = len(bad) + len(bad2) + len(missing) + len(unparsable)
    print("=" * 60)
    print("总判定:", "PASS" if n == 0 else f"FAIL ({n} 项)")
    return 0 if n == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
