# -*- coding: utf-8 -*-
"""R789d: 定义级线性化 A 的**共同随机数(CRN)**验证 —— 消除采样噪声

两个独立检验：
 (V1) 有限差分：ΔΦ = Φ(a−ε, pmf+ε·e_j) − Φ(a, pmf)（ε=0.08，**同种子 CRN**），
      与定义级公式 A[:,j]·ε 逐格比对（应在噪声内吻合）。
 (V2) 输运衰减：ν^{(0)} = ν* + ε(e_j − e_0) 与 ν* 用 CRN 同步迭代，测 TV 每步比值
      → 应趋于 ρ(A)。

CRN 的关键：采样消耗的随机数数量必须**与测度无关**（固定 K, ua, u1, u2 的抽取顺序）。

用法: python research/finiten/census_crn.py [c] [M] [nsamp] [iters] [eps] [T] [seed]
落盘: decycling_results/finiten/census_crn.json
"""
import sys
import json

import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_density_op import iterate, step  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def draw_crn(rng, c, n, a, pmf, edges, Kmax=40):
    """测度无关随机数：先 K，再 (ua,u1,u2)。同种子两次调用 ⟹ 完美耦合。"""
    K = np.minimum(rng.poisson(c, n), Kmax)
    ntot = int(K.sum())
    starts = np.zeros(n, dtype=np.int64)
    np.cumsum(K[:-1], out=starts[1:])
    ua = rng.random(ntot)
    u1 = rng.random(ntot)
    u2 = rng.random(ntot)
    is_atom = ua < a
    cdf = np.cumsum(pmf)
    tot = cdf[-1]
    u = u1 * tot
    idx = np.clip(np.searchsorted(cdf, u, side='right'), 0, len(pmf) - 1)
    vals = edges[idx] + u2 * (edges[idx + 1] - edges[idx])
    vals[is_atom] = 0.0
    return vals, starts, K, ntot


def phi_step(rng, c, n, a, pmf, edges, M, Kmax=40):
    vals, starts, K, ntot = draw_crn(rng, c, n, a, pmf, edges, Kmax)
    dp = step(vals, starts, K, n)
    a_new = float(np.mean(dp <= 0.0))
    b0 = np.clip(np.searchsorted(edges, dp, side='right') - 1, 0, M - 1)
    pos = dp > 0
    cnt = np.bincount(b0[pos], minlength=M).astype(float)
    s = cnt.sum()
    pmf_new = cnt / s * (1 - a_new) if s > 0 else pmf
    return a_new, pmf_new, ntot


def tv(a1, p1, a2, p2):
    return 0.5 * (np.abs(p1 - p2).sum() + abs(a1 - a2))


def run(c, M, nsamp, iters, eps, T, seed=0, X=0.5, reps=8):
    a0, pmf0 = 0.2, np.ones(M)
    a, pmf, edges, tvav, _ = iterate(c, M, X, nsamp, iters, a0, pmf0, seed=seed)
    print(f'converged a={a:.4f} m_f={pmf.sum():.4f}', flush=True)
    out = {'c': c, 'M': M, 'nsamp': nsamp, 'iters': iters, 'eps': eps, 'T': T,
           'atom_mass': round(a, 5), 'pos_mass': round(float(pmf.sum()), 5)}
    A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=seed + 5, reps=3)
    rho_def = float(np.max(np.abs(ev)))
    out['rho_definitional'] = round(rho_def, 5)
    out['colsum_abs_max'] = float(np.abs(A.sum(axis=0)).max())
    print(f'rho_definitional={rho_def:.5f}  colsum_max={out["colsum_abs_max"]:.2e}', flush=True)

    # ---- V1: 有限差分（CRN） ----
    js = [1, M // 4, M // 2, (3 * M) // 4, M - 1]
    fd = {}
    for rep in range(reps):
        for jj in js:
            rngb = np.random.default_rng(seed + 2000 + rep)
            rngp = np.random.default_rng(seed + 2000 + rep)   # 同种子 ⟹ CRN
            ab, pb, _ = phi_step(rngb, c, nsamp, a, pmf, edges, M)
            a2 = a - eps
            p2 = pmf.copy()
            p2[jj] += eps
            ap, pp, _ = phi_step(rngp, c, nsamp, a2, p2, edges, M)
            fd.setdefault(str(jj), []).append((pp - pb) / eps)
    fdmean = {k: np.mean(v, axis=0) for k, v in fd.items()}
    cmp = {}
    for jj in js:
        pred = A[:, jj]
        emp = fdmean[str(jj)]
        nz = np.abs(pred) > 5e-4
        if nz.sum() > 0:
            rel = float(np.linalg.norm(emp[nz] - pred[nz]) / np.linalg.norm(pred[nz]))
        else:
            rel = None
        cmp[str(jj)] = {
            'corr': round(float(np.corrcoef(pred, emp)[0, 1]), 4),
            'rel_err_on_support': round(rel, 4) if rel is not None else None,
            'l1_pred': round(float(np.abs(pred).sum()), 4),
            'l1_emp': round(float(np.abs(emp).sum()), 4),
            'pred_topbox': int(np.argmax(np.abs(pred))),
            'emp_topbox': int(np.argmax(np.abs(emp))),
        }
        print(f'  FD j={jj}: {cmp[str(jj)]}', flush=True)
    out['FD_validation'] = cmp

    # ---- V2: 输运衰减（CRN） ----
    tr = {}
    for jj in (M // 2, M - 1):
        h = np.zeros(M)
        h[jj] = 1.0
        a1, p1 = a - eps, pmf + eps * h
        a2v, p2v = a, pmf
        rng1 = np.random.default_rng(seed + 3000)
        rng2 = np.random.default_rng(seed + 3000)
        ds = []
        for t in range(T):
            a1, p1, _ = phi_step(rng1, c, nsamp, a1, p1, edges, M)
            a2v, p2v, _ = phi_step(rng2, c, nsamp, a2v, p2v, edges, M)
            ds.append(tv(a1, p1, a2v, p2v))
        ratios = [ds[t + 1] / ds[t] for t in range(len(ds) - 1) if ds[t] > 1e-14]
        tr[str(jj)] = {
            'd_series': [float(f'{x:.4e}') for x in ds],
            'ratio_mean_last15': round(float(np.mean(ratios[-15:])), 4) if ratios else None,
        }
        print(f'  transport j={jj}: ratios_last={[round(r,3) for r in ratios[-8:]]}', flush=True)
    out['transport'] = tr
    return out


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 80
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 60000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    eps = float(sys.argv[5]) if len(sys.argv) > 5 else 0.08
    T = int(sys.argv[6]) if len(sys.argv) > 6 else 25
    seed = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    out = run(c, M, nsamp, iters, eps, T, seed=seed)
    p = out_path('finiten', 'census_crn.json')
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(out, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()
