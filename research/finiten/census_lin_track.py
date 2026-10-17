# -*- coding: utf-8 -*-
"""R789c: 定义级 ρ 的**操作性验证**（扰动输运）+ 天花板原子对照

目的：用两条独立路径确认/推翻 R789 的"密度口径 ρ(3) ≈ 0.30 ≪ 1"结论。
  (A) 扰动输运：ν^{(0)} = ν* + ε·h（h 零均值），与 ν* 用**配对随机数**(CRN)同步迭代，
      测 ‖ν^{(t)} − ν*‖_TV 的每步衰减比 → 应趋于定义级谱半径。
  (B) 天花板原子对照：往 ν* 注入质量 δ_{θmax}（模拟"粒子口径的浮点天花板原子"），
      重算定义级 ρ → 按 R777 应趋于 1。若无明显上升，说明实现有误。

用法: python research/finiten/census_lin_track.py [c] [M] [nsamp] [iters] [eps] [T] [seed]
落盘: decycling_results/finiten/census_lin_track.json
"""
import sys
import json

import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.census_density_op import iterate, step  # noqa: E402
from research.finiten.census_lin_definitional import lin_operator  # noqa: E402


def draw_pair(rng, c, n, a, pmf, edges):
    """与 draw_config 同构，返回 (vals, starts, K)。"""
    from research.finiten.census_density_op import draw_config
    return draw_config(rng, c, n, a, edges, pmf)


def state_step(rng, c, n, edges, a, pmf, M):
    vals, starts, K = draw_pair(rng, c, n, a, pmf, edges)
    dp = step(vals, starts, K, n)
    a_new = float(np.mean(dp <= 0.0))
    b0 = np.clip(np.searchsorted(edges, dp, side='right') - 1, 0, M - 1)
    pos = dp > 0
    cnt = np.bincount(b0[pos], minlength=M).astype(float)
    s = cnt.sum()
    pmf_new = cnt / s * (1 - a_new) if s > 0 else pmf
    return a_new, pmf_new


def tv(a1, p1, a2, p2):
    return 0.5 * (np.abs(p1 - p2).sum() + abs(a1 - a2))


def transport_test(c, M, X, a, pmf, nsamp, eps, T, seed=0, direction=None):
    edges = np.linspace(0.0, X, M + 1)
    if direction is None:
        h = np.zeros(M)
        j = M - 1
        h[j] = 1.0
        h[0] -= 1.0
    else:
        h = direction.copy()
    h = h - h.mean()
    # 归一为"移动 eps 总质量"
    h = h / max(np.abs(h).sum(), 1e-12) * 1.0
    a1, p1 = a + eps * (-1.0), pmf + eps * h * 1.0
    p1 = np.maximum(p1, 0.0)
    a1 = float(a1)
    s = p1.sum() + a1
    p1, a1 = p1 / s, a1 / s
    a2, p2 = a, pmf
    d0 = tv(a1, p1, a2, p2)
    rng1 = np.random.default_rng(seed + 1)
    rng2 = np.random.default_rng(seed + 1)   # 配对 CRN
    ratios = []
    logs = []
    for t in range(T):
        a1, p1 = state_step(rng1, c, nsamp, edges, a1, p1, M)
        a2, p2 = state_step(rng2, c, nsamp, edges, a2, p2, M)
        d = tv(a1, p1, a2, p2)
        logs.append(d)
        if t > 0 and logs[t - 1] > 1e-12:
            ratios.append(d / logs[t - 1])
    return {
        'd0': float(f'{d0:.3e}'),
        'd_series': [float(f'{x:.3e}') for x in logs],
        'ratio_last20_mean': float(np.mean(ratios[-20:])) if ratios else None,
        'ratio_last20_median': float(np.median(ratios[-20:])) if ratios else None,
    }


def run(c, M, nsamp, iters, eps, T, seed=0, X=0.5):
    a0, pmf0 = 0.2, np.ones(M)
    a, pmf, edges, tvav, _ = iterate(c, M, X, nsamp, iters, a0, pmf0, seed=seed)
    print(f'converged a={a:.4f} m_f={pmf.sum():.4f}', flush=True)
    out = {'c': c, 'M': M, 'nsamp': nsamp, 'eps': eps, 'T': T,
           'atom_mass': round(a, 5), 'pos_mass': round(float(pmf.sum()), 5)}
    # (A) 输运测试
    tr = transport_test(c, M, X, a, pmf, nsamp, eps, T, seed=seed + 11)
    out['transport'] = tr
    print('transport:', json.dumps({k: v for k, v in tr.items() if k != 'd_series'}), flush=True)
    print('  d_series:', tr['d_series'][:12], '...', tr['d_series'][-6:], flush=True)
    # (B) 天花板原子对照
    for dm in (0.0, 0.05, 0.2):
        pmfX = pmf.copy()
        aX = a
        if dm > 0:
            # 把 dm 质量搬到最末格（天花板）
            pmfX = pmf * (1 - dm)
            pmfX[-1] += dm * (1 - a)
            aX = a
        A, ev, LJ, evj, L0 = lin_operator(c, M, X, aX, pmfX, nsamp, seed=seed + 5, reps=2)
        out[f'rho_ceiling_atom_{dm}'] = round(float(np.max(np.abs(ev))), 5)
        print(f'  ceiling_atom_mass={dm}: rho_definitional={out[f"rho_ceiling_atom_{dm}"]}', flush=True)
    return out


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 80
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 60000
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    eps = float(sys.argv[5]) if len(sys.argv) > 5 else 0.01
    T = int(sys.argv[6]) if len(sys.argv) > 6 else 40
    seed = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    out = run(c, M, nsamp, iters, eps, T, seed=seed)
    p = out_path('finiten', 'census_lin_track.json')
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(out, f, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()
