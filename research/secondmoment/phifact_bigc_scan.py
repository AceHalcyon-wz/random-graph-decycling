# -*- coding: utf-8 -*-
"""F2 大 c 侧 α_P2 快扫（第 43 轮承接第 42 轮主攻）。

复活判据（第 39 轮精化）：α_P2(c) 逼近 α_d(c)，且需 α_P2 > α_u := 1 − u_∞(c)
才对 P3 上界有竞争力。本脚本对给定 c 在 α_u 两侧扫 α，用同口径判据
margin(α) = 2·φ(0) − φ_max 定位翻转点（margin=0 即 α_P2）。

复用 phifact_hi（第 38 轮精度压实版）。t 网格 = {k·(1/α−1)/8 : k=0..7}（与
c=3 落盘 phifact_hi_scan_c3.json 同口径）。

用法:
  python phifact_bigc_scan.py --probe            # 单点成本探测 (c=4 α=0.78 t=0.1)
  python phifact_bigc_scan.py --c 4              # c=4 快扫（后台）
  python phifact_bigc_scan.py --c 4 --alphas 0.76,0.78,0.80
"""
import argparse
import json
import sys
import time

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from research.secondmoment.phifact_hi import phifact_hi


def scan_c(c, alphas, out_json, nt=8):
    res = {}
    for alpha in alphas:
        key = f"{alpha:g}"
        if key in res:
            continue
        t_max = (1.0 / alpha - 1.0)
        t_grid = [k * t_max / nt for k in range(nt)]  # nt 点含 t=0
        phi0 = phifact_hi(0.0, alpha, c)[0]
        rows = []
        phi_max = -np.inf
        t_star = None
        for t in t_grid:
            phi, det = phifact_hi(t, alpha, c)
            if np.isfinite(phi):
                rows.append([t, phi])
                if phi > phi_max:
                    phi_max = phi
                    t_star = t
        margin = 2.0 * phi0 - phi_max
        res[key] = dict(phi0=phi0, phi_max=phi_max, t_star=t_star,
                        margin=margin, t_rows=rows)
        print(f"c={c} alpha={alpha:.3f} phi0={phi0:.4f} "
              f"phi_max={phi_max:.4f} t_star={t_star:.4f} "
              f"margin={margin:+.4f}", flush=True)
        if out_json:
            with open(out_json, "w", encoding="utf-8") as f:
                json.dump(res, f, indent=1, ensure_ascii=False)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", type=float, default=4.0)
    ap.add_argument("--alphas", type=str, default="0.76,0.78,0.80")
    ap.add_argument("--out", type=str, default=None)
    ap.add_argument("--nt", type=int, default=8)
    ap.add_argument("--probe", action="store_true")
    args = ap.parse_args()

    if args.probe:
        t0 = time.time()
        phi, det = phifact_hi(0.1, 0.78, args.c)
        dt = time.time() - t0
        print(f"[probe] c={args.c} alpha=0.78 t=0.1 phi={phi:.4f} "
              f"elapsed={dt:.2f}s", flush=True)
        return

    alphas = [float(x) for x in args.alphas.split(",")]
    out_json = args.out or (
        r"D:\Users\15272\Desktop\AI4MATH\decycling_results\secondmoment"
        rf"\phifact_hi_scan_c{args.c:g}.json")
    scan_c(args.c, alphas, out_json, nt=args.nt)
    print(f"done -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
