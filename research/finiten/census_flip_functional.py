# -*- coding: utf-8 -*-
"""R803: flip 泛函 F(c) 数值曲线 + R802 符号裁定 + m_k 正级数形式 + renewal 根验证

理论（R803 纸面推导）：
  分块本征方程（P 列随机，Q=P[1:,1:] killed 内部核，beta=P[1:,0]，p=P[0,1:]，b0=P[0,0]）：
      mu = b0 + <p, (mu I - Q)^{-1} beta>          （renewal 特征方程，mu = lambda/c）
  在 mu = -1/c 处求值并乘 -1：
      F_minus(c) := 1/c + b0 - <p, (Q + I/c)^{-1} beta> = 0   <-- flip 条件（本推导为减号）
  R802 写的是加号（F₋ := 1/c + b0 + <...>），与本推导矛盾——本脚本数值裁定。
  生成函数形式：m_k := <p, Q^k beta> >= 0（存活 k 步再泄漏的概率，全正），
      M(z) = sum_k m_k z^k = <p,(I - zQ)^{-1} beta>（|z| < 1/rho(Q) 内 Neumann 收敛），
      flip 泛函 <p,(Q+I/c)^{-1}beta> = (1/s) M(-1/s)（s=1/c，z=-c 超出收敛半径，解析延拓）。
  稳定性（|lambda_atom|<1）<=> F_minus(c) > 0（G 增 + 根在 -1/c 右侧）。

用法: python research/finiten/census_flip_functional.py <shard> <nshard> [M] [nsamp] [iters] [reps]
      shard/nshard = 把 (c,seed) 网格按序分片（多进程并行，断点续跑按点落盘）
落盘: decycling_results/finiten/census_flip_<c>_<seed>.json（逐点）
      + census_flip_merged.json（合并）
"""
import sys
import json
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_damped import damped_iterate  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402

CS = [2.0, 3.0, 4.0, 4.5, 5.0, 5.25, 5.4, 5.5, 5.6, 5.75, 6.0]
SEEDS = [0, 1]


def analyze(c, M, nsamp, iters, reps, seed):
    a, pmf, edges, tvav = damped_iterate(c, M, 0.5, nsamp, iters, 0.3, 0.2,
                                         np.ones(M), seed=seed)
    A, ev, LJ, evj, L0 = lin_operator(c, M, 0.5, a, pmf, nsamp,
                                      seed=seed + 5, reps=reps)
    P = (A + L0[:, None]) / c
    colsum_err = float(np.abs(P.sum(axis=0) - 1.0).max())
    b0 = float(P[0, 0])
    beta = P[1:, 0].copy()
    prow = P[0, 1:].copy()
    Q = P[1:, 1:]
    n = Q.shape[0]
    evQ = np.linalg.eigvals(Q)
    minre_Q = float(evQ.real.min())
    rho_Q = float(np.abs(evQ).max())
    s = 1.0 / c
    dist_pole = float(np.min(np.abs(evQ + s)))   # dist(-1/c, spec(Q))
    # flip 泛函（直接解）
    y = np.linalg.solve(Q + s * np.eye(n), beta)
    Rf = float(prow @ y)
    F_minus = 1.0 / c + b0 - Rf
    F_plus = 1.0 / c + b0 + Rf
    # m_k 正级数
    r = c / (c + 1.0)
    v = beta.copy()
    mk = []
    for k in range(160):
        mk.append(float(prow @ v))
        v = Q @ v
    mk = np.array(mk)
    ks = np.arange(160)
    series = float(np.sum(mk * r ** (ks + 1)))
    Ltot = float(prow @ np.linalg.solve(np.eye(n) - Q, beta))  # 总泄漏概率
    # renewal 根：G(mu) = mu - b0 - <p,(mu I - Q)^{-1}beta>，扫描找变号（避开极点）
    I = np.eye(n)
    grid = np.concatenate([np.linspace(-0.49, -0.002, 400),
                           np.linspace(0.002, 0.49, 400)])
    gvals = np.empty_like(grid)
    for i, mu in enumerate(grid):
        try:
            gvals[i] = mu - b0 - float(prow @ np.linalg.solve(mu * I - Q, beta))
        except Exception:
            gvals[i] = np.nan
    # 变号根（相邻有限同号异号），并记录 |G| 最小点
    roots = []
    for i in range(len(grid) - 1):
        g1, g2 = gvals[i], gvals[i + 1]
        if np.isfinite(g1) and np.isfinite(g2) and g1 * g2 < 0:
            # 二分 30 步
            lo, hi, glo = grid[i], grid[i + 1], g1
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                gm = mid - b0 - float(prow @ np.linalg.solve(mid * I - Q, beta))
                if not np.isfinite(gm):
                    break
                if glo * gm <= 0:
                    hi = mid
                else:
                    lo, glo = mid, gm
            roots.append(round(0.5 * (lo + hi), 8))
    # atom 模（函数空间 g=v/mu，g[0] 最大者）与内部族顶
    wA, vA = np.linalg.eig(A)
    mu_full = a * (np.arange(M) == 0) + pmf
    Gsp = vA / np.maximum(mu_full[:, None], 1e-12)
    g0abs = np.abs(Gsp[0])
    ka = int(np.argmax(g0abs))
    lam_atom = float(wA[ka].real)
    scale = abs(Gsp[ka, 0])
    mask_int = g0abs < 1e-3 * scale
    lam_int = float(np.max(wA[mask_int].real)) if mask_int.any() else None
    # 块恒等式验证（带号 mu = lam_atom/c）
    mu_a = lam_atom / c
    try:
        Ga = mu_a - b0 - float(prow @ np.linalg.solve(mu_a * I - Q, beta))
    except Exception:
        Ga = None
    return {
        'c': c, 'seed': seed, 'M': M, 'nsamp': nsamp, 'iters': iters, 'reps': reps,
        'atom_mass': round(a, 6), 'tv_tail': round(tvav, 5),
        'colsum_err': round(colsum_err, 6),
        'b0': round(b0, 6),
        'rho_Q': round(rho_Q, 6), 'min_re_specQ': round(minre_Q, 6),
        'dist_-1/c_to_specQ': round(dist_pole, 6),
        'Rf': round(Rf, 6),
        'F_minus': round(F_minus, 6), 'F_plus': round(F_plus, 6),
        'series_sum_r': round(series, 6),
        'L_total_leak': round(Ltot, 6),
        'm_k_head': [round(float(x), 6) for x in mk[:16]],
        'renewal_roots_neg': roots[:6],
        'lambda_atom': round(lam_atom, 6),
        'mu_atom': round(mu_a, 6),
        'G_at_mu_atom': (round(float(Ga), 8) if Ga is not None and np.isfinite(Ga) else None),
        'lambda_int_top': (round(lam_int, 6) if lam_int is not None else None),
        'check_flip_consistency': round(F_minus + (mu_a + s) * 0, 9),  # placeholder
    }


def main():
    shard = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    nshard = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    M = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    nsamp = int(sys.argv[4]) if len(sys.argv) > 4 else 120000
    iters = int(sys.argv[5]) if len(sys.argv) > 5 else 2000
    reps = int(sys.argv[6]) if len(sys.argv) > 6 else 3
    pts = [(c, sd) for i, c in enumerate(CS) for sd in SEEDS
           if (i * len(SEEDS) + SEEDS.index(sd)) % nshard == shard]
    for c, sd in pts:
        frag = Path(out_path('finiten', f'census_flip_{c}_{sd}.json'))
        if frag.exists():
            print(f'skip c={c} s={sd} (done)', flush=True)
            continue
        try:
            res = analyze(c, M, nsamp, iters, reps, sd)
            frag.write_text(json.dumps(res, indent=1), encoding='utf-8')
            print(f"c={c} s={sd}: F-={res['F_minus']} F+={res['F_plus']} "
                  f"b0={res['b0']} rhoQ={res['rho_Q']} minReQ={res['min_re_specQ']} "
                  f"mu_atom={res['mu_atom']} G(mu_a)={res['G_at_mu_atom']}", flush=True)
        except Exception:
            print(f'FAIL c={c} s={sd}', flush=True)
            traceback.print_exc()
    # 合并
    merged = {}
    for c in CS:
        for sd in SEEDS:
            f = Path(out_path('finiten', f'census_flip_{c}_{sd}.json'))
            if f.exists():
                merged[f'{c}_{sd}'] = json.loads(f.read_text(encoding='utf-8'))
    Path(out_path('finiten', 'census_flip_merged.json')).write_text(
        json.dumps(merged, indent=1), encoding='utf-8')
    print('merged saved', flush=True)


if __name__ == '__main__':
    main()
