# -*- coding: utf-8 -*-
"""第 4 轮 a1（ER 口径）：Zhou-2013 有限温度 RS + 熵截断 → θ_RS(c)。

用法：
  python research/statphys/cavity_rs_entropy_scan.py --model er10 --coarse    # 冒烟测试
  python research/statphys/cavity_rs_entropy_scan.py --model er3.0            # 单点
  python research/statphys/cavity_rs_entropy_scan.py --all                    # 全表

校准目标：c=10 → θ_RS ≈ 0.483（Zhou 2013 正文明确给出的 ρ₀≈0.517）。
输出：decycling_results/cavity/rs_entropy_scan.json。
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling import cavity as cv       # noqa: E402
from decycling.paths import out as _out  # noqa: E402


def parse_model(s):
    if s.startswith("rr"):
        return ("rr", int(s[2:]))
    if s.startswith("er"):
        return ("er", float(s[2:]))
    raise ValueError(s)


def run(model, coarse=False):
    if coarse:
        betas = np.round(np.arange(0.5, 20.01, 1.0), 4)
        N, relax, meas = 32768, 200, 40
    else:
        betas = np.round(np.arange(0.5, 24.01, 0.5), 4)
        N, relax, meas = 131072, 250, 60
    t0 = time.time()
    res = cv.rs_entropy_scan(model, betas=betas, N=N, relax=relax,
                             meas=meas, seed=0)
    res["runtime_s"] = round(time.time() - t0, 1)
    res["params"] = dict(N=N, relax=relax, meas=meas,
                         betas=[float(b) for b in betas])
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", type=str)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--coarse", action="store_true")
    args = ap.parse_args()

    out = _out("cavity", "rs_entropy_scan.json")
    models = ([("er", 10.0)] if (args.model == "er10" and args.coarse)
              else [("er", c) for c in (1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0)]
              if args.all else [parse_model(args.model)])
    for model in models:
        tag = f"{model[0]}{model[1]}"
        res = run(model, coarse=args.coarse)
        rows = res["rows"]
        print(f"== {tag}: theta_RS={res['theta']} beta*={res['beta_star']} "
              f"({res['runtime_s']}s)", flush=True)
        for b, p, e, s, r in rows[:: 4 if not args.coarse else 2]:
            print(f"   beta={b:5.1f} Phi={p:+.5f} e={e:.5f} "
                  f"s={s:+.5f} rho={r:.5f}", flush=True)
        data = {}
        if os.path.exists(out):
            try:
                data = json.loads(open(out, encoding="utf-8").read())
            except Exception:
                data = {}
        data[tag] = res
        with open(out, "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
