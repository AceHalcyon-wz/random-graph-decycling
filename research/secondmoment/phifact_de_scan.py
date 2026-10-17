# -*- coding: utf-8 -*-
"""DE 增强版 φ_fact 快扫（第 44 轮）：用 phifact_de 重扫大 c，修正内层欠收敛。
用法: python phifact_de_scan.py --c 6 --alphas 0.60,0.63,0.66,0.68 [--nt 8]
"""
import argparse
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from research.secondmoment.phifact_de import phifact_de


def scan_c(c, alphas, out_json, nt=8):
    res = {}
    for alpha in alphas:
        key = f"{alpha:g}"
        t_max = (1.0 / alpha - 1.0)
        t_grid = [k * t_max / nt for k in range(nt)]
        phi0 = phifact_de(0.0, alpha, c)[0]
        rows = []
        phi_max = -np.inf
        t_star = None
        for t in t_grid:
            phi, det = phifact_de(t, alpha, c)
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
    ap.add_argument("--c", type=float, default=6.0)
    ap.add_argument("--alphas", type=str, default="0.60,0.63,0.66,0.68")
    ap.add_argument("--nt", type=int, default=8)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    alphas = [float(x) for x in args.alphas.split(",")]
    out_json = args.out or (
        r"D:\Users\15272\Desktop\AI4MATH\decycling_results\secondmoment"
        rf"\phifact_de_scan_c{args.c:g}.json")
    scan_c(args.c, alphas, out_json, nt=args.nt)
    print(f"done -> {out_json}")


if __name__ == "__main__":
    main()
