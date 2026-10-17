"""R404-R406: 定点率函数 R(alpha; d) 的 K→∞ 外推（判定 R(1-theta_RS(d)) 的符号）.

为什么是"定点率"而非阈值:
  E0(G_{n,d}) >= (1 - alpha_1) n 恒成立（一阶矩）。统一猜想 E0 = theta_RS(d) 要求
  1 - alpha_1 <= theta_RS(d)。二者之差由 **R(1-theta_RS) 的符号**裁决：
      R(1-theta_RS) > 0  ⟺  alpha_1 > 1-theta_RS  ⟺  1-alpha_1 < theta_RS  （猜想安全）
      R(1-theta_RS) < 0  ⟺  alpha_1 < 1-theta_RS  ⟺  1-alpha_1 > theta_RS  （一阶矩证伪 RS 值，
                                                                        且给出更强下界）
  有限 K 的 DP 率含 O(ln n / n) 修正（n = k/alpha），量级 ~0.02-0.09 >> 待判定的
  |R| ~ 0.003，故必须外推后定符号。

模型:  R_K = R_inf + b * ln(n)/n + c/n ,  n = K/alpha   （3 点以上最小二乘）
用法:  python research/bounds/pf_rate_extrap_point.py [--d 5] [--Ks 120,160,200,250] [--mult]
"""
from __future__ import annotations

import argparse
import json
import sys
from math import log
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from decycling.paths import out as result_path

from research.bounds.pf_multiplicity_rate import table, THETA_RS
import research.bounds.pseudoforest_firstmoment as pf


def rate_K(alpha, d, K, mult=False):
    N = table(d, K, mult=mult)
    return float(pf.fm_rate(alpha, d, N, K)), N


def extrapolate(Ks, vals, alpha):
    Ks = np.asarray(Ks, dtype=float)
    v = np.asarray(vals, dtype=float)
    n = Ks / alpha
    A = np.column_stack([np.ones_like(Ks), np.log(n) / n, 1.0 / n])
    coef, *_ = np.linalg.lstsq(A, v, rcond=None)
    resid = float(np.max(np.abs(A @ coef - v)))
    # 两参数模型（仅 ln n / n）作稳健性对照
    A2 = np.column_stack([np.ones_like(Ks), np.log(n) / n])
    c2, *_ = np.linalg.lstsq(A2, v, rcond=None)
    r2 = float(np.max(np.abs(A2 @ c2 - v)))
    return float(coef[0]), float(coef[1]), float(coef[2]), resid, float(c2[0]), r2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=str, default="5,6,8,10")
    ap.add_argument("--Ks", type=str, default="120,160,200")
    ap.add_argument("--alpha", type=str, default="")   # 覆盖 1-theta_RS
    ap.add_argument("--mult", action="store_true")
    args = ap.parse_args()
    Ks = [int(x) for x in args.Ks.split(",")]
    res = {"meta": {"Ks": Ks, "mult": args.mult}, "rows": {}}
    for d in [int(x) for x in args.d.split(",")]:
        alpha = float(args.alpha) if args.alpha else 1.0 - THETA_RS[d]
        vals = []
        for K in Ks:
            r, _ = rate_K(alpha, d, K, mult=args.mult)
            vals.append(r)
        ri, b, c, resid, r2i, r2 = extrapolate(Ks, vals, alpha)
        # 斜率 |R'|（K=Ks[-1] 上中心差分）用于把 R 的符号翻译成 alpha_1 的位移
        h = 0.004
        N = table(d, Ks[-1], mult=args.mult)
        rp = float(pf.fm_rate(min(alpha + h, 0.995), d, N, Ks[-1]))
        rm = float(pf.fm_rate(max(alpha - h, 0.05), d, N, Ks[-1]))
        slope = (rp - rm) / ((min(alpha + h, 0.995)) - max(alpha - h, 0.05))
        row = {"alpha": alpha, "theta_RS": THETA_RS[d],
               "R_K": {str(K): round(v, 6) for K, v in zip(Ks, vals)},
               "R_inf": round(ri, 6), "R_inf_2p": round(r2i, 6),
               "coef_b": round(b, 4), "coef_c": round(c, 4),
               "resid": round(resid, 6), "resid_2p": round(r2, 6),
               "slope_dR_dalpha": round(slope, 3),
               "delta_alpha1": round(ri / slope, 6),
               "bound_est": round(1.0 - (alpha + ri / slope), 6),
               "dev_to_theta": round(1.0 - (alpha + ri / slope) - THETA_RS[d], 6),
               "sign": "POS" if ri > 0 else "NEG"}
        res["rows"][str(d)] = row
        print(f"d={d}: R_inf(1-theta)={ri:+.5f} (2p {r2i:+.5f}) sign={row['sign']} "
              f"| slope={slope:.2f} | 1-a1_est={row['bound_est']:.5f} "
              f"(theta {THETA_RS[d]}, dev {row['dev_to_theta']:+.5f}) resid={resid:.1e}")
    p = result_path("firstmoment", "pf_rate_extrap_point.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
