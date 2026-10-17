# -*- coding: utf-8 -*-
"""R798: Q 谱测度细化 + resolvent 特征方程数值验证 + 跨 M 模匹配

R797 确立精确特征方程 λ = b₀ + ⟨p, (λ−Q)⁻¹β⟩（0 为再生原子），且 λ = ρ₂(P)
位于 Q 谱内部（ρ(Q) ≈ 0.5 ≫ λ ≈ 0.18）。本脚本：
  (a) **resolvent 方程的正确性验证**：在数值谱上直接求 F(λ) = b₀ + ⟨p,(λ−Q)⁻¹β⟩ − λ
      的实根，检验 ρ₂(P) 是否为根（强正确性检查——推导若错则整个再生分解失效）；
  (b) **谱测度细化**：非正规双正交展开下，各 Q 本征模对 (λ−Q)⁻¹β 的贡献
      |⟨p,v_i⟩⟨w_i,β⟩| / |λ − λ_i|——判"单一主导项（束缚态）"vs"多项可比（连续谱）"；
  (c) **跨 M 模匹配**：顶本征向量在 M ∈ {100,200,400} 的插值重叠 |⟨g_M,g_M'⟩| /
      范数——判"同一连续模"vs"不同离散模"（修 R796 的 L1 伪效应）。

用法: python research/finiten/census_q_spectrum.py [cs] [M] [nsamp] [iters] [reps]
落盘: decycling_results/finiten/census_q_spectrum.json
"""
import sys
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def build(c, M, nsamp, iters, reps, seed=0):
    X = 0.5
    a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, iters, 0.3, 0.2,
                                         np.ones(M), seed=seed)
    A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=seed + 99, reps=reps)
    return a, pmf, edges, A, L0


def resolvent_roots(P, c, lam_grid):
    """F(λ) = b₀ + ⟨p,(λ−Q)⁻¹β⟩ − λ 在实 λ 网格上的值与变号区间。"""
    M = P.shape[0]
    Q = P[1:, 1:]
    b0 = P[0, 0]
    p = P[0, 1:]                      # 杀灭概率行向量（内部 → 0）
    beta = P[1:, 0]                   # 重启分布（0 → 内部）
    vals = []
    for lam in lam_grid:
        R = np.linalg.solve(lam * np.eye(M - 1) - Q, beta)
        vals.append(b0 + float(p.dot(R)) - lam)
    return np.array(vals), b0, p, beta


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                             else ['4.0', '5.0', '5.5', '6.0'])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 120000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    reps = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    X = 0.5
    res = {}
    for c in cs:
        a, pmf, edges, A, L0 = build(c, M, nsamp, iters, reps)
        P = (A + L0[:, None]) / c
        rhoA = float(np.max(np.abs(np.linalg.eigvals(A))))
        lam = rhoA / c                     # ρ₂(P)
        Q = P[1:, 1:]
        evQ = np.linalg.eigvals(Q)
        lam_grid = np.linspace(max(0.02, lam - 0.06), min(0.65, lam + 0.06), 260)
        vals, b0, p, beta = resolvent_roots(P, c, lam_grid)
        # 变号区间 ⟹ F 的实根
        roots = []
        for i in range(len(lam_grid) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
                roots.append(round(float(0.5 * (lam_grid[i] + lam_grid[i + 1])), 5))
        # F 在 λ = ρ₂(P) 处的残差（正确性检查）
        R = np.linalg.solve(lam * np.eye(M - 1) - Q, beta)
        F_resid = b0 + float(p.dot(R)) - lam
        # 谱测度：非正规双正交展开（Q = W Λ W⁻¹），(λ−Q)⁻¹β 的模分解
        wQ, V = np.linalg.eig(Q)
        Winv = np.linalg.inv(V)
        coef = Winv.dot(beta)              # β = V @ coef
        left_p = p.dot(V)                  # ⟨p, v_i⟩
        contrib = np.abs(left_p * coef / (lam - wQ))
        order = np.argsort(-contrib)
        top_terms = [(int(i), round(float(wQ[i].real), 4), round(float(contrib[i]), 4))
                     for i in order[:8]]
        # β 在 |λ_i − λ| 最近的 5 个模上的质量集中度
        res[str(c)] = {
            'rho_A': round(rhoA, 5), 'rho2_P': round(lam, 5),
            'rho_Q': round(float(np.max(np.abs(evQ))), 5),
            'F_resid_at_rho2': float(f'{F_resid:.3e}'),
            'F_roots_in_window': roots[:6],
            'b0': round(float(b0), 5),
            'kill_mean': round(float(p.sum()), 5),
            'top_contrib_terms': top_terms,
            'contrib_concentration': round(float(contrib[order[0]] / contrib.sum()), 4),
        }
        print(f"c={c}: rho_A={rhoA:.4f} lam={lam:.4f} rho_Q={res[str(c)]['rho_Q']:.4f} "
              f"F(λ*)={F_resid:+.2e} roots={roots[:4]} "
              f"conc={res[str(c)]['contrib_concentration']:.3f}", flush=True)
    # 跨 M 模匹配（c=5.5）
    match = {}
    for c in (5.5,):
        gs = {}
        for Mx in (100, 200, 400):
            a, pmf, edges, A, L0 = build(c, Mx, nsamp, iters, 3 if Mx <= 200 else 2)
            w, v = np.linalg.eig(A)
            k = int(np.argmax(np.abs(w)))
            g = np.real(v[:, k])
            gs[Mx] = (0.5 * (edges[:-1] + edges[1:]), g / np.sqrt((g * g).sum()))
        grid = np.linspace(0.0005, 0.4995, 500)
        interp = {Mx: np.interp(grid, mid, g) for Mx, (mid, g) in gs.items()}
        for M1 in (100, 200, 400):
            for M2 in (100, 200, 400):
                if M1 < M2:
                    x, y = interp[M1], interp[M2]
                    ov = abs(float(x.dot(y)) / np.sqrt(float(x.dot(x)) * float(y.dot(y))))
                    match[f'{M1}-{M2}'] = round(ov, 4)
        # 顶 6 模之间的两两重叠（M=200 内部，判簇简并度）
        w, v = np.linalg.eig(A)
        idx = np.argsort(-np.abs(w))[:6]
        G = np.real(v[:, idx])
        G = G / np.linalg.norm(G, axis=0, keepdims=True)
        match['top6_overlap_max_M200'] = round(float(np.abs(G.T.dot(G))[np.triu_indices(6, 1)].max()), 4)
    res['mode_match'] = match
    print('mode match:', match, flush=True)
    p = Path(str(ROOT), 'decycling_results', 'finiten', 'census_q_spectrum.json')
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()
