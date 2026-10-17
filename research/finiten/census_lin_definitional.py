# -*- coding: utf-8 -*-
"""R789b: census 算子的**定义级线性化**（无 J 约定歧义）

对象：非线性映射 Φ: ν ↦ law(δ'⁺)，δ' = D − (S−1)⁺，K~Poisson(c)，输入 iid ~ ν。
线性化 = 对"把 ε 质量从 0 原子搬到格 j"的扰动做方向导数（零均值切空间基 {e_j − e_0}）：
    dΦ(b)/dε_j = Σ_k P(K=k)·k·E_{others}[ P_{X~U(cell j)}(ψ(X)∈b) − 1[ψ(0)∈b] ]
    其中 ψ(x; others) = 把**被标记槽位**取值为 x 时的输出，u = S_o − 1：
        ψ(x) = max(0, max(x, D_o) − max(0, u + x))
本式是**定义**（不是任何 J/tie 约定），只需每槽位的 (D_o, S_o)（去掉自己的 max/和，用 top-2）。

用法: python research/finiten/census_lin_definitional.py [c] [M] [nsamp] [iters] [reps] [seed]
落盘: decycling_results/finiten/census_lin_definitional.json
"""
import sys
import json

import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_density_op import (  # noqa: E402
    iterate, draw_config, seg_max, seg_sum)


def second_max(vals, K, starts, n):
    out = np.zeros(n)
    nz = np.flatnonzero(K)
    if nz.size:
        D = np.maximum.reduceat(vals, starts[nz])
        Drep = np.repeat(D, K[nz])
        vmask = np.where(vals >= Drep, -np.inf, vals)
        out[nz] = np.maximum.reduceat(vmask, starts[nz])
        out[nz] = np.where(np.isfinite(out[nz]), out[nz], 0.0)
    return out


def lin_operator(c, M, X, a, pmf, nsamp, seed=0, reps=3, chunk=30000):
    edges = np.linspace(0.0, X, M + 1)
    mid = 0.5 * (edges[:-1] + edges[1:])
    L = np.zeros((M, M))
    L0 = np.zeros(M)
    LJ = np.zeros((M, M))     # J 权重口径（对照）
    LJ0 = np.zeros(M)
    ntot_tot = 0
    for rep in range(reps):
        rng = np.random.default_rng(seed + 1000 * rep)
        vals, starts, K = draw_config(rng, c, nsamp, a, edges, pmf)
        n = len(K)
        ntot = len(vals)
        ntot_tot += ntot
        seg_ids = np.repeat(np.arange(n), K)
        D = seg_max(vals, K, starts, n)
        S = seg_sum(vals, K, starts, n)
        D2 = second_max(vals, K, starts, n)
        D_rep = np.repeat(D, K)
        S_rep = np.repeat(S, K)
        D2_rep = np.repeat(D2, K)
        at_max = vals >= D_rep
        D_o = np.where(at_max, D2_rep, D_rep)
        D_o = np.where(np.isfinite(D_o), D_o, 0.0)
        S_o = S_rep - vals
        u = S_o - 1.0
        psi0 = np.maximum(D_o - np.maximum(u, 0.0), 0.0)
        b0 = np.clip(np.searchsorted(edges, psi0, side='right') - 1, 0, M - 1)
        L0 += np.bincount(b0, minlength=M)
        # J 口径：J = 1[at_max] − 1[S>1]（正槽）+ 原子槽规则
        w = at_max.astype(float)
        J = np.where(vals > 0, w - (S_rep > 1.0), 0.0)
        atom = vals <= 0
        if atom.any():
            Ja = (D_rep == 0).astype(float) - ((D_rep > 0) & (S_rep > 1.0)).astype(float)
            J = np.where(atom, Ja, J)
        par_box = np.clip(np.searchsorted(edges, vals, side='right') - 1, 0, M - 1)
        np.add.at(LJ.ravel(), b0 * M + par_box, J)
        LJ0 += np.bincount(b0, minlength=M)
        # 定义级：对每个格 j 的 X
        for s in range(0, ntot, chunk):
            sl = slice(s, min(s + chunk, ntot))
            xo = D_o[sl]; uu = u[sl]
            Do = np.maximum(D_o[sl, None], mid[None, :])          # (m, M)
            psi = np.maximum(Do - np.maximum(uu[:, None] + mid[None, :], 0.0), 0.0)
            b = np.clip(np.searchsorted(edges, psi.ravel(), side='right') - 1, 0, M - 1)
            b = b.reshape(psi.shape)
            for j in range(M):
                L[:, j] += np.bincount(b[:, j], minlength=M)
    # 归一化：A[b,j] = E_{samples}[ Σ_{slots} (·) ] = Σ_k P(K=k)·k·E(·)
    # ⟹ 除以 **样本数**（不是槽位数）；除以槽位数会引入 1/c 因子（R789 修正）
    L /= (nsamp * reps)
    L0 /= (nsamp * reps)
    LJ /= np.maximum(LJ0[:, None] * reps, 1e-12)
    A = L - L0[:, None]
    ev = np.linalg.eigvals(A)
    ev = ev[np.argsort(-np.abs(ev))]
    evj = np.linalg.eigvals(LJ)
    evj = evj[np.argsort(-np.abs(evj))]
    return A, ev, LJ, evj, L0 / max(1, 1)


def run(c, M, nsamp, iters, reps, seed=0, X=0.5):
    edges = np.linspace(0.0, X, M + 1)
    a0, pmf0 = 0.2, np.ones(M)
    a, pmf, edges, tvav, tvlast = iterate(c, M, X, nsamp, iters, a0, pmf0, seed=seed)
    print(f'converged: a={a:.4f} m_f={pmf.sum():.4f} tv_tail={tvav:.1e}', flush=True)
    A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=seed + 5, reps=reps)
    out = {
        'c': c, 'M': M, 'nsamp': nsamp, 'iters': iters, 'reps': reps,
        'atom_mass': round(a, 5), 'pos_mass': round(float(pmf.sum()), 5),
        'rho_definitional': round(float(np.max(np.abs(ev))), 5),
        'top6_definitional_abs': [round(float(abs(z)), 5) for z in ev[:6]],
        'top6_definitional_real': [round(float(z.real), 5) for z in ev[:6]],
        'rho_J_convention': round(float(np.max(np.abs(evj))), 5),
        'top6_J_abs': [round(float(abs(z)), 5) for z in evj[:6]],
        'L0_top_row_share': round(float(L0[-1] / max(L0.sum() / M, 1e-12)), 2),
        'diag_L_minus_L0_tail': [round(float(A[b, b]), 5) for b in range(M - 4, M)],
        'diag_L_minus_L0_head': [round(float(A[b, b]), 5) for b in range(4)],
    }
    return out


def main():
    cs = [float(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [3.0]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 80000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    reps = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    res = {}
    for c in cs:
        out = run(c, M, nsamp, iters, reps, seed=seed)
        res[str(c)] = out
        print(f'== c={c}: rho_def={out["rho_definitional"]} top6={out["top6_definitional_abs"]}',
              flush=True)
    p = out_path('finiten', 'census_lin_definitional.json')
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()
