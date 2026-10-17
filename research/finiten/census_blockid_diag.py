# -*- coding: utf-8 -*-
"""R800: c=6 分块恒等式失败诊断（R798(iv) 的异常判决）

R798 发现 μ = P00 + P01(μI−P11)⁻¹P10 在 c ≤ 5.5 对顶特征值精确成立、c=6 给 F=−0.717。
本脚本对 c ∈ {5.5, 5.75, 6.0} 逐项排查：
  (a) 顶 8 本征值与本征向量的 g₀、Σg（1ᵀA=0 检查）；
  (b) μ* 与 spec(P11) 的最小距离 + (μI−P11) 的条件数（病态 solve 判决）；
  (c) F(μ) 在 μ* 邻域细网格的剖面（真根 vs 极点）；
  (d) σ(A)\\{0} = c·σ(P|_{1^⊥}) 的一致性（谱关系验证）。

用法: python research/finiten/census_blockid_diag.py [cs] [M] [nsamp] [iters] [reps]
落盘: decycling_results/finiten/census_blockid_diag.json
"""
import sys
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                             else ['5.5', '5.75', '6.0'])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 120000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    reps = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    X = 0.5
    res = {}
    for c in cs:
        a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, iters, 0.3, 0.2,
                                             np.ones(M), seed=0)
        A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=99, reps=reps)
        P = (A + L0[:, None]) / c
        # A 的顶 8 本征对
        wA, vA = np.linalg.eig(A)
        order = np.argsort(-np.abs(wA))
        top = []
        for k in order[:8]:
            g = vA[:, k]
            top.append({
                'lam': [round(float(wA[k].real), 5), round(float(wA[k].imag), 5)],
                'abs': round(float(abs(wA[k])), 5),
                'g0': round(float(abs(g[0])), 4),
                'sum_g': float(f'{float(np.sum(g)):.2e}'),
            })
        # 谱关系：σ(A)\{0} vs c·σ(P|_{1^⊥})
        wP = np.linalg.eigvals(P)
        restP = np.sort(np.abs(wP[np.abs(wP) < 0.9]))[::-1]
        restA = np.sort(np.abs(wA[np.abs(wA) > 1e-9]))[::-1]
        c_restP = np.sort(c * np.abs(wP[np.abs(wP) < 0.9]))[::-1]
        n_cmp = min(len(restA), len(c_restP), 10)
        spec_dev = float(np.max(np.abs(restA[:n_cmp] - c_restP[:n_cmp])))
        # μ* 与 spec(P11) 的距离 + 条件数
        mu = float(np.max(np.abs(wA)))
        mu = mu / c
        Q = P[1:, 1:]
        evQ = np.linalg.eigvals(Q)
        d_min = float(np.min(np.abs(evQ - mu)))
        k_th = float(np.linalg.cond(mu * np.eye(M - 1) - Q))
        # F 细网格剖面
        grid = np.linspace(mu - 0.02, mu + 0.02, 81)
        b0 = float(P[0, 0]); prow = P[0, 1:]; beta = P[1:, 0]
        fvals = []
        for lam in grid:
            try:
                R = np.linalg.solve(lam * np.eye(M - 1) - Q, beta)
                fvals.append(round(float(b0 + float(prow.dot(R)) - lam), 4))
            except Exception:
                fvals.append(None)
        res[str(c)] = {
            'rho_A': round(float(np.max(np.abs(wA))), 5), 'mu': round(mu, 5),
            'rho_Q': round(float(np.max(np.abs(evQ))), 5),
            'top8': top, 'spec_rel_dev': float(f'{spec_dev:.2e}'),
            'dist_mu_to_specQ11': float(f'{d_min:.2e}'),
            'cond_muI_minus_P11': float(f'{k_th:.2e}'),
            'F_profile_min': float(f'{min(v for v in fvals if v is not None):.3f}'),
            'F_profile_max': float(f'{max(v for v in fvals if v is not None):.3f}'),
            'F_profile': fvals,
            'atom_mass': round(a, 5), 'tv_tail': round(tvav, 5),
        }
        t0 = top[0]
        print(f"c={c}: mu={mu:.4f} rho_Q={res[str(c)]['rho_Q']:.4f} "
              f"top|g0|={t0['g0']:.3f} sum_g={t0['sum_g']} "
              f"spec_dev={spec_dev:.1e} dist_to_specQ11={d_min:.1e} "
              f"cond={k_th:.1e} F_range=[{res[str(c)]['F_profile_min']},"
              f"{res[str(c)]['F_profile_max']}]", flush=True)
    p = Path(str(ROOT), 'decycling_results', 'finiten', 'census_blockid_diag.json')
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()
