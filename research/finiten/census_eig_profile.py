# -*- coding: utf-8 -*-
"""R796: 顶本征向量的 M-收敛性——连续本征函数存在性判决（R794 的后续）

R794 判定顶模是"连续谱细结构"（粗粒化不可解释）。本脚本对 c ∈ {5.0, 5.5} ×
M ∈ {100, 200, 400} 提取 A 的顶本征向量（符号固定），插值到公共网格后算两两 L1
距离：若偏差随 M → 0（O(1/M)），连续本征函数存在 ⟹ Fredholm 方程 Pφ = φ/c 的
谱方法可行；若不收敛，则顶模仍是离散化绑定的（前向算子的连续谱理论须重审）。

用法: python research/finiten/census_eig_profile.py [cs] [seed]
落盘: decycling_results/finiten/census_eig_profile.json
"""
import sys
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def top_eigvec(A, edges):
    w, v = np.linalg.eig(A)
    k = int(np.argmax(np.abs(w)))
    lam = float(np.real(w[k]))
    g = np.real(v[:, k])
    if g[np.argmax(np.abs(g))] < 0:
        g = -g
    g = g / np.sqrt(np.sum(g * g))          # L2 归一（箱离散）
    lam_abs = float(abs(w[k]))
    return lam_abs, g


def profile(c, M, nsamp, iters, reps, seed):
    X = 0.5
    a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, iters, 0.3, 0.2, np.ones(M), seed=seed)
    A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=seed + 99, reps=reps)
    rhoA = float(np.max(np.abs(ev)))
    lam, g = top_eigvec(A, edges)
    mid = 0.5 * (edges[:-1] + edges[1:])
    return {'rho_A': rhoA, 'lam': lam, 'atom': a, 'mid': mid.tolist(), 'g': g.tolist()}


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['5.0', '5.5'])]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    Ms = (100, 200, 400)
    nsamp, iters = 120000, 2000
    res = {}
    for c in cs:
        res[str(c)] = {}
        for M in Ms:
            reps = 3 if M <= 200 else 2
            r = profile(c, M, nsamp, iters, reps, seed)
            res[str(c)][str(M)] = r
            print(f'c={c} M={M}: rho_A={r["rho_A"]:.4f} atom={r["atom"]:.4f}', flush=True)
        # 公共网格上的两两 L1 距离（分段线性插值；归一化到同面积）
        grid = np.linspace(0.0025, 0.4975, 40)

        def interp(M):
            r = res[str(c)][str(M)]
            return np.interp(grid, r['mid'], r['g'])

        dists = {}
        for i, M1 in enumerate(Ms):
            for M2 in Ms[i + 1:]:
                p, q = interp(M1), interp(M2)
                # L1 距离（面积归一后）
                p = p / max(np.trapezoid(np.abs(p), grid), 1e-12)
                q = q / max(np.trapezoid(np.abs(q), grid), 1e-12)
                dists[f'{M1}-{M2}'] = round(float(0.5 * np.trapezoid(np.abs(p - q), grid)), 5)
        res[str(c)]['L1_pairs'] = dists
        print(f'c={c} L1 pairwise: {dists}', flush=True)
    p = Path(str(ROOT), 'decycling_results', 'finiten',
             f'census_eig_profile_c{"_".join(str(c).replace(".", "") for c in cs)}.json')
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()
