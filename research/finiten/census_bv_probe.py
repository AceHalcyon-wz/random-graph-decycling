# -*- coding: utf-8 -*-
"""R852: census 线性化算子的 BV/Lasota–Yorke 探针（R850 移植价值 1 的数值预检）.

动机（R850，arXiv:2609.11189 方向全变差技术）：R576-A 排除了 entrywise 正算子族
上界，但 BV/TV 密度类未被排除。对质量向量口径（‖f‖₁=1），三角不等式给出
无符号相消的单标量界
    TV(A f) ≤ max_j TV(A e_j) · ‖f‖₁ =: ‖A‖_TV，TV(v)=Σ_i|v_{i+1}−v_i|，
若 ‖A‖_TV < 1 则 ρ(A) < 1 获 Lasota–Yorke 型（C=0 一步版）解析证书，
F₋ 的 M→∞ 连续极限谱理论（BV 紧性 ⟹ 离散谱）随之合法化。
判据：‖A‖_TV（与 killed 版 Q 同表）< 1 ⟹ BV 路线开启；≫1 ⟹ 廉价关闭。
注意：此处 TV 为质量向量离散变差；密度口径差 h=X/M 因子，只影响 M→∞ 标度
不改变 <1/>1 判决的定性（固定 M 下）。

用法: python research/finiten/census_bv_probe.py [--cs 3,4,5,5.4,6] [--M 100]
落盘: decycling_results/finiten/census_bv_probe.json
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def tv_cols(mat):
    """逐列离散总变差与逐列质量。"""
    return (np.abs(np.diff(mat, axis=0)).sum(axis=0), mat.sum(axis=0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cs", default="3,4,5,5.4,6")
    ap.add_argument("--M", type=int, default=100)
    ap.add_argument("--nsamp", type=int, default=120000)
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()
    M = args.M
    res = {}
    for c in [float(x) for x in args.cs.split(",")]:
        a, pmf, edges, tvav = damped_iterate(c, M, 0.5, args.nsamp, 2000,
                                             0.3, 0.2, np.ones(M), seed=0)
        A, ev, LJ, evj, L0 = lin_operator(c, M, 0.5, a, pmf, args.nsamp,
                                          seed=99, reps=args.reps)
        P = (A + L0[:, None]) / c
        Q = P[1:, 1:]
        tA, mA = tv_cols(A)
        tQ, mQ = tv_cols(Q)
        tLJ, _ = tv_cols(LJ)
        rhoA = float(np.max(np.abs(ev)))
        rhoQ = float(np.max(np.abs(np.linalg.eigvals(Q))))
        rec = {
            "rho_A": round(rhoA, 6),
            "tv_norm_A": round(float(tA.max()), 6),
            "l1_norm_A": round(float(np.abs(A).sum(axis=0).max()), 6),
            "rho_Q_killed": round(rhoQ, 6),
            "tv_norm_Q": round(float(tQ.max()), 6),
            "tv_norm_LJ": round(float(tLJ.max()), 6),
            "col_mass_min": round(float(mA.min()), 6),
            "col_mass_max": round(float(mA.max()), 6),
            "col_tv_argmax_A": int(np.argmax(tA)),
            "col_tv_argmax_Q": int(np.argmax(tQ)),
            "bv_route_open": bool(tA.max() < 1.0),
        }
        res[str(c)] = rec
        print(f"c={c}: ρ(A)={rhoA:.4f} ‖A‖_TV={tA.max():.4f} "
              f"‖A‖_col1={rec['l1_norm_A']:.4f} | ρ(Q)={rhoQ:.4f} "
              f"‖Q‖_TV={tQ.max():.4f} | 列质量[{mA.min():.3f},{mA.max():.3f}] "
              f"BV路线={'开' if rec['bv_route_open'] else '关'}", flush=True)
    p = Path(str(ROOT), "decycling_results", "finiten", "census_bv_probe.json")
    p.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("saved", p)


if __name__ == "__main__":
    main()
