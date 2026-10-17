"""R399-R401: alpha_1(d) 的 K→∞ 外推（含/不含定向多重性两口径）与 theta_RS(d) 三方对照.

动机（R399）: 有限 K 的 DP 率含 O(ln n / n) 修正（n = k/alpha），其量级 ~0.09 远大于
待判定的 1-alpha_1 与 theta_RS 的 ~0.002 级差异（R372 "d=5 常数 ±1e-4" 精度前沿）。
故阈值必须外推后再比较。

模型:  alpha_1(K) = alpha_1(inf) + c1 * ln(K)/K + c2 / K      （最小二乘拟合）
输出: 1 - alpha_1(inf) 与 theta_RS(d) 的差（符号决定统一猜想 E0 = theta_RS 的生死）:
      R(1-theta_RS) > 0  <=>  1-alpha_1 < theta_RS  （猜想安全）
      R(1-theta_RS) < 0  <=>  1-alpha_1 > theta_RS  （一阶矩证伪猜想，且给出更强下界）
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


def alpha1(d, K, mult):
    N = table(d, K, mult=mult)
    return float(pf.threshold(d, N, K))


def fit_inf(Ks, vals):
    """拟合 alpha_1(K) = a_inf + c1 ln K / K + c2 / K."""
    Ks = np.asarray(Ks, dtype=float)
    v = np.asarray(vals, dtype=float)
    A = np.column_stack([np.ones_like(Ks), np.log(Ks) / Ks, 1.0 / Ks])
    coef, *_ = np.linalg.lstsq(A, v, rcond=None)
    pred = A @ coef
    return float(coef[0]), float(coef[1]), float(coef[2]), float(np.max(np.abs(pred - v)))


def fit_inf_n(Ks, vals, alpha0=0.6):
    """模型 B（R353 口径）: alpha_1(K) = a_inf + b * ln(n)/n,  n = K / alpha0."""
    Ks = np.asarray(Ks, dtype=float)
    v = np.asarray(vals, dtype=float)
    n = Ks / alpha0
    A = np.column_stack([np.ones_like(Ks), np.log(n) / n])
    coef, *_ = np.linalg.lstsq(A, v, rcond=None)
    pred = A @ coef
    return float(coef[0]), float(coef[1]), float(np.max(np.abs(pred - v)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Ks", type=str, default="40,60,80,100,120")
    ap.add_argument("--dmin", type=int, default=5)
    ap.add_argument("--dmax", type=int, default=8)
    args = ap.parse_args()
    Ks = [int(x) for x in args.Ks.split(",")]

    res = {"meta": {"Ks": Ks, "model": "a1(K)=a1inf+c1*lnK/K+c2/K"}, "rows": {}}
    for d in range(args.dmin, args.dmax + 1):
        a0 = [alpha1(d, K, False) for K in Ks]
        a1 = [alpha1(d, K, True) for K in Ks]
        i0, c1_0, c2_0, r0 = fit_inf(Ks, a0)
        i1, c1_1, c2_1, r1 = fit_inf(Ks, a1)
        trs = THETA_RS.get(d)
        row = {
            "alpha1_K": {str(K): round(a, 6) for K, a in zip(Ks, a0)},
            "alpha1mult_K": {str(K): round(a, 6) for K, a in zip(Ks, a1)},
            "alpha1_inf": round(i0, 6), "alpha1mult_inf": round(i1, 6),
            "fit_resid": round(r0, 6), "fit_resid_mult": round(r1, 6),
            "theta_RS": trs,
            "bound_inf": round(1.0 - i0, 6), "bound_mult_inf": round(1.0 - i1, 6),
        }
        b0, s0, q0 = fit_inf_n(Ks, a0)
        b1, s1, q1 = fit_inf_n(Ks, a1)
        row["alpha1_inf_B"] = round(b0, 6)
        row["alpha1mult_inf_B"] = round(b1, 6)
        row["bound_inf_B"] = round(1.0 - b0, 6)
        row["bound_mult_inf_B"] = round(1.0 - b1, 6)
        row["fitB_resid"] = round(q0, 6)
        row["fitB_resid_mult"] = round(q1, 6)
        if trs is not None:
            row["dev_inf"] = round(1.0 - i0 - trs, 6)
            row["dev_mult_inf"] = round(1.0 - i1 - trs, 6)
            row["dev_inf_B"] = round(1.0 - b0 - trs, 6)
            row["dev_mult_inf_B"] = round(1.0 - b1 - trs, 6)
        res["rows"][str(d)] = row
        print(f"d={d}: A: 1-a1={row['bound_inf']:.5f} (dev {row.get('dev_inf')}) | "
              f"mult {row['bound_mult_inf']:.5f} (dev {row.get('dev_mult_inf')}) || "
              f"B: 1-a1={row['bound_inf_B']:.5f} (dev {row.get('dev_inf_B')}) | "
              f"mult {row['bound_mult_inf_B']:.5f} (dev {row.get('dev_mult_inf_B')}) | "
              f"theta={trs} | resid A={r0:.1e} B={q0:.1e}")

    p = result_path("firstmoment", "pf_alpha1_extrap.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
