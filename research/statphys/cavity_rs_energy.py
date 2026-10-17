# -*- coding: utf-8 -*-
"""第 4 轮 a1：RS / 能量型 1RSB 空腔复现 θ(c)，与 u_∞ / SA / ℓ 对照。

用法：
  python research/statphys/cavity_rs_energy.py --model rr3          # d=3 校准点
  python research/statphys/cavity_rs_energy.py --model er3.0        # 单个 ER 点
  python research/statphys/cavity_rs_energy.py --all                # 全表（后台并行用）
  python research/statphys/cavity_rs_energy.py --conv               # N_p / N 收敛性检查

输出：decycling_results/cavity/cavity_theta.json（--all 时合并）。
参数依据：单点计时 ~25-40 s（N=49152, np_mul=8, relax=250, meas=100）。
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling import cavity as cv          # noqa: E402
from decycling.paths import out as _out     # noqa: E402

PROD = dict(N=49152, relax=250, meas=100)
YS = (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0)


def parse_model(s):
    if s.startswith("rr"):
        return ("rr", int(s[2:]))
    if s.startswith("er"):
        return ("er", float(s[2:]))
    raise ValueError(s)


def run_model(model, tag):
    t0 = time.time()
    res = cv.scan_model(model, ys=YS, seed=0, np_mul=8, **PROD)
    res["label"] = tag
    res["runtime_s"] = round(time.time() - t0, 1)
    res["params"] = dict(**PROD, np_mul=8, ys=list(YS))
    return res


def convergence_check():
    """ER c=3 在 y* 附近对 N 与 np_mul 的稳定性。"""
    rows = []
    for N, nmul in [(24576, 4), (49152, 8), (98304, 8), (49152, 16)]:
        for y in (2.0, 3.0, 4.0):
            r = cv.popdyn(("er", 3.0), y=y, N=N, relax=250, meas=100,
                          seed=1, np_mul=nmul)
            rows.append(dict(N=N, np_mul=nmul, y=y, f=r["f"], g=r["g"],
                             sigma=r["sigma"]))
            print(f"N={N:6d} np_mul={nmul:2d} y={y:.1f} "
                  f"f={r['f']:.6f} g={r['g']:.6f} Sigma={r['sigma']:+.6f}",
                  flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", type=str, help="rr3 / er3.0 / ...")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--conv", action="store_true")
    args = ap.parse_args()

    out = _out("cavity", "cavity_theta.json")
    if args.conv:
        rows = convergence_check()
        with open(out, "w", encoding="utf-8") as fh:
            json.dump({"convergence": rows}, fh, ensure_ascii=False, indent=1)
        return

    models = ([("rr", 3)] + [("er", c) for c in (1.5, 2.0, 3.0, 4.0, 6.0, 8.0)]
              if args.all else [parse_model(args.model)])
    for model in models:
        tag = f"{'rr' if model[0]=='rr' else 'er'}{model[1]}"
        res = run_model(model, tag)
        print(f"== {tag}: e_RS={res['rs']:.6f} y*={res['y_star']:.4f} "
              f"theta={res['theta']:.6f} ({res['runtime_s']}s)", flush=True)
        for d in res["scan"]:
            print(f"   y={d['y']:5.2f} f={d['f']:.6f} g={d['g']:.6f} "
                  f"Sigma={d['sigma']:+.6f} <g>={d['mean_gamma']:.4f}",
                  flush=True)
        # 合并写盘（多进程各自写 tag 键）
        data = {}
        if out.exists():
            try:
                data = json.loads(out.read_text(encoding="utf-8"))
            except Exception:
                data = {}
        data[tag] = res
        with open(out, "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
