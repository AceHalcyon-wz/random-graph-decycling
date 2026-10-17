"""R407：b(d) 精度审计 —— 森林一阶矩阈值 vs 伪森林一阶矩阈值的 K→∞ 极限。

背景（R404-A 的后果链）：
  R404-A 证得 φ(G)−E0(G) ≤ u(G) = O(n/log n) = o(n)（ER 与随机正则皆然），
  故 E0 与 φ 同极限 ⟹ 森林一阶矩下界 b(d) 同时也是 E0 的下界：
      E0(G_{n,d})/n ≥ b(d) − o(1).
  而已落盘的伪森林一阶矩阈值给 E0 ≥ (1−α₁^PF(∞))n，二者在 d=5 相差
      0.38101 − 0.37847 = 2.5e-3  ≫  单机 5e-4 的误差。
  若"森林率 = 伪森林率"（定理 E 的机制：exp(U) 只带来 k^{1/4} 多项式因子）
  在正则系综同样成立，则两个阈值在 K→∞ 应当重合，落差 2.5e-3 必为
  b(d) 的有限 K 伪影；本脚本用同一台机器（pseudoforest_firstmoment）在
  forest_only=True / False 两种模式下做 K 扫描 + 双模型外推来裁决。

输出：decycling_results/firstmoment/forest_vs_pf_threshold.json
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out                                    # noqa: E402
from research.bounds.pseudoforest_firstmoment import (              # noqa: E402
    npf_log_table, threshold)


def alpha1(d, K, forest_only):
    Nlog = npf_log_table(d, K, forest_only=forest_only)
    return float(threshold(d, Nlog, K)), Nlog


def fit_inf(Ks, vals):
    """模型 A: a(K) = a_inf + c*ln K/K + b/K；模型 B: a_inf + c*ln K/K。"""
    Ks = np.asarray(Ks, float)
    v = np.asarray(vals, float)
    XA = np.column_stack([np.ones_like(Ks), np.log(Ks) / Ks, 1.0 / Ks])
    XB = np.column_stack([np.ones_like(Ks), np.log(Ks) / Ks])
    outA = np.linalg.lstsq(XA, v, rcond=None)[0]
    outB = np.linalg.lstsq(XB, v, rcond=None)[0]
    rA = float(np.max(np.abs(XA @ outA - v)))
    rB = float(np.max(np.abs(XB @ outB - v)))
    return dict(modelA=float(outA[0]), residA=rA,
                modelB=float(outB[0]), residB=rB)


def run(ds=(3, 4, 5, 6, 7, 8), Ks=(60, 100, 150, 200, 300, 400), verbose=True):
    rows = []
    for d in ds:
        af, ap = [], []
        for K in Ks:
            t0 = time.time()
            a_f, _ = alpha1(d, K, True)
            a_p, _ = alpha1(d, K, False)
            af.append(a_f)
            ap.append(a_p)
            if verbose:
                print(f"  d={d} K={K}: alpha1_F={a_f:.6f} "
                      f"alpha1_PF={a_p:.6f} diff={a_p - a_f:+.6f} "
                      f"[{time.time() - t0:.0f}s]", flush=True)
        fF = fit_inf(Ks, af)
        fP = fit_inf(Ks, ap)
        row = dict(d=int(d), Ks=list(Ks), alpha1_F=af, alpha1_PF=ap,
                   fit_F=fF, fit_PF=fP,
                   b_fm=[1.0 - a for a in af], pf_bound=[1.0 - a for a in ap],
                   b_inf=1.0 - fF["modelA"], pf_inf=1.0 - fP["modelA"],
                   gap_inf=fP["modelA"] - fF["modelA"])
        rows.append(row)
        if verbose:
            print(f"  ==> d={d}: 1−α₁^F(∞)={row['b_inf']:.5f} "
                  f"1−α₁^PF(∞)={row['pf_inf']:.5f} "
                  f"gap(α)={row['gap_inf']:+.5f}", flush=True)
    path = out("firstmoment", "forest_vs_pf_threshold.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1, ensure_ascii=False)
    return rows, path


if __name__ == "__main__":
    import argparse
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--ds", type=int, nargs="+", default=[3, 4, 5, 6, 7, 8])
    ap_.add_argument("--Ks", type=int, nargs="+",
                     default=[60, 100, 150, 200, 300, 400])
    a = ap_.parse_args()
    rows, path = run(tuple(a.ds), tuple(a.Ks))
    print("saved", path)
