# -*- coding: utf-8 -*-
"""R843: F₋(c) 余量的量化分解——Q-盘内 resolvent 条件数.

F₋(c) = 1/c + b₀ − ⟨p,(Q+I/c)⁻¹β⟩（R802/R809）。解析界需要知道
resolvent 在 −1/c 处的条件性：本脚本量化
  (a) dist(−1/c, σ(Q))：翻转点与 killed 链谱的距离；
  (b) ‖(Q+I/c)⁻¹‖₂：resolvent 范数（= 1/min_s |s|, s ∈ σ(Q+I/c)）；
  (c) ⟨p,(Q+I/c)⁻¹β⟩ 的逐项分解（p/β 谱投影）；
  (d) F₋(c) 的三成分（1/c、b₀、resolvent 项）随 c 的归因。
若 resolvent 范数被 |最小奇异值| 主导且 dist 有限，则 F₋ 的解析界
可走「Q 谱与 −1/c 的分离 + p/β 与本征向量的重叠」两步。

用法: python research/finiten/census_q_resolvent.py [--cs 3,4,5,5.4,5.5,6] [--M 100]
落盘: decycling_results/finiten/census_q_resolvent.json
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cs", default="3,4,5,5.4,5.5,6")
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
        b0 = float(P[0, 0])
        p_row = P[0, 1:].copy()
        beta = P[1:, 0].copy()
        Q = P[1:, 1:].copy()
        Ic = np.eye(M - 1) / c
        R = np.linalg.inv(Q + Ic)
        rterm = float(p_row @ R @ beta)
        fminus = 1.0 / c + b0 - rterm
        # Q 谱与 −1/c 的距离
        evQ = np.linalg.eigvals(Q)
        dist = float(np.min(np.abs(evQ + 1.0 / c)))
        # resolvent 范数与其谱来源
        evR = np.linalg.eigvals(R)
        rnorm = float(np.max(np.abs(evR)))
        # p/β 在 Q 主本征向量上的重叠（主导项定位）
        wQ, vQ = np.linalg.eig(Q)
        kb = int(np.argmax(np.real(wQ)))
        qb = np.real(vQ[:, kb])
        qb = qb / np.linalg.norm(qb)
        ov_p = float(np.abs(p_row @ qb))
        ov_b = float(np.abs(beta @ qb))
        res[str(c)] = {
            "F_minus": round(fminus, 6), "one_over_c": round(1 / c, 6),
            "b0": round(b0, 6), "resolvent_term": round(rterm, 6),
            "dist_neg1c_sigmaQ": round(dist, 6),
            "resolvent_norm2": round(rnorm, 6),
            "Q_perron": round(float(np.real(wQ[kb])), 6),
            "p_overlap_qsd": round(ov_p, 6), "beta_overlap_qsd": round(ov_b, 6),
        }
        print(f"c={c}: F₋={fminus:+.5f} = 1/c({1/c:.4f}) + b₀({b0:.4f}) "
              f"− R项({rterm:.4f}) | dist(−1/c,σ(Q))={dist:.4f} "
              f"‖R‖₂={rnorm:.3f} Q-Perron={np.real(wQ[kb]):.4f}", flush=True)
    p = Path(str(ROOT), "decycling_results", "finiten",
             "census_q_resolvent.json")
    p.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("saved", p)


if __name__ == "__main__":
    main()
