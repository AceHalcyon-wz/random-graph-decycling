# -*- coding: utf-8 -*-
"""R790: 阻尼密度迭代（修 R789 中 c≥6 不收敛）+ 大 c 的定义级 ρ

R789 的密度迭代在 c ≥ 6 无收敛平台（TV ~0.35 @1500 迭代 ≫ MC 噪声 ~0.01），
疑为"边缘剖面慢漂移 / 振荡"。本脚本引入**分布级阻尼**
    ν_{t+1} = (1−d)·ν_t + d·T(ν_t)
（与 `cavity.popdyn_rs` 的分布级阻尼同语义；逐指标阻尼是 bug，见 §4 陷阱 3），
并以阻尼后收敛态建定义级线性化算子（`census_lin_definitional.lin_operator`）算 ρ。

用法: python research/finiten/census_damped.py [cs 逗号分隔] [M] [nsamp] [iters] [damp] [reps]
落盘: decycling_results/finiten/census_damped.json
"""
import sys
import json

import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_density_op import draw_config, step  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def damped_iterate(c, M, X, nsamp, iters, damp, a0, pmf0, seed=0, tail=200):
    rng = np.random.default_rng(seed)
    edges = np.linspace(0.0, X, M + 1)
    a, pmf = float(a0), np.array(pmf0, float)
    pmf = pmf / pmf.sum() * (1 - a)
    tvs = []
    for it in range(iters):
        vals, starts, K = draw_config(rng, c, nsamp, a, edges, pmf)
        dp = step(vals, starts, K, nsamp)
        a_raw = float(np.mean(dp <= 0.0))
        b0 = np.clip(np.searchsorted(edges, dp, side='right') - 1, 0, M - 1)
        cnt = np.bincount(b0[dp > 0], minlength=M).astype(float)
        s = cnt.sum()
        pmf_raw = cnt / s * (1 - a_raw) if s > 0 else pmf
        a_new = (1 - damp) * a + damp * a_raw
        pmf_new = (1 - damp) * pmf + damp * pmf_raw
        tv = 0.5 * (np.abs(pmf_new - pmf).sum() + abs(a_new - a))
        a, pmf = a_new, pmf_new
        if it >= iters - tail:
            tvs.append(tv)
    return a, pmf, edges, float(np.mean(tvs))


def main():
    cs = [float(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [6.0]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 60000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 1500
    damp = float(sys.argv[5]) if len(sys.argv) > 5 else 0.3
    reps = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    X = 0.5
    res = {}
    for c in cs:
        a, pmf, edges, tvav = damped_iterate(c, M, X, nsamp, iters, damp, 0.2, np.ones(M), seed=0)
        top = edges[np.searchsorted(np.cumsum(pmf) / pmf.sum(), 0.999)]
        A, ev, LJ, evj, L0 = lin_operator(c, M, X, a, pmf, nsamp, seed=7, reps=reps)
        rho = float(np.max(np.abs(ev)))
        rhoabs = float(np.max(np.abs(np.linalg.eigvals(np.abs(A)))))
        res[str(c)] = {
            'damp': damp, 'iter': iters, 'tv_tail_mean': round(tvav, 5),
            'atom_mass': round(a, 5), 'pos_mass': round(float(pmf.sum()), 5),
            'q999': round(float(top), 5),
            'rho_definitional': round(rho, 5),
            'rho_abs': round(rhoabs, 5),
            'norm_inf': round(float(np.abs(A).sum(axis=1).max()), 3),
            'norm_2': round(float(np.linalg.norm(A, 2)), 4),
            'top6': [round(float(abs(z)), 5) for z in ev[:6]],
        }
        print(f'c={c}: tv_tail={tvav:.4f} a={a:.4f} q999={top:.4f} '
              f'rho={rho:.4f} rho|A|={rhoabs:.4f} ||A||2={res[str(c)]["norm_2"]}', flush=True)
    p = out_path('finiten', 'census_damped.json')
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()
