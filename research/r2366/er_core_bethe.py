# -*- coding: utf-8 -*-
"""
R2366 · 直接在 P1a 定义域 (真实 ER 2-核) 上测 (U) 的正确口径读数

R2365 的随机 3-正则 R 结点是大 girth 族, 而 ER 2-核 girth=3 (D-86)、
度剖面 Poisson(lam)|_{>=3}、平均度 4.07 (c=3). 按 §0.4(d) 口径先验,
本脚本不用代理族, 直接对真实 ER 2-核精确判定

    r = (1/n_c) log( Z_exact / Z_B ),
    Z_exact(beta) = mu^{n_c} Ztilde(1/mu),    mu=e^{-beta},
    Z_B = cavity.py 的 Zhou-2013 BP-Bethe (prod z_i / prod z_ij).

这是 §2.1 的 (U) 在 (1-定向 site-bond / Bethe) 正确口径下的第一批
ER 定义域读数, 与 R2362(forest GF)/R2363(单环 Perron)/R2364(P 扇 BP)
的口径都不同.

判别性 control:
  - 接受: 树上 Z_B=Z; C3 正确口径逐图反例 (Z>Z_B);
  - 拒绝: 单环 Perron lam1^{n_c} 作参照 (给出符号相反的误判);
  - 拒绝: forest GF (1+w)^m 作参照;
  - 拒绝: 把 2-核外的树挂边计入 n (口径错配).
输出: 每个 c 的 r 均值/极值/符号分布, 及 r 随 n_c 的标度.
"""
import json, sys, io
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import sympy as sp

sys.path.insert(0, '.')
from decycling.statphys.cavity import bp_tree_bethe_Z
sys.path.insert(0, 'research/r2363')
from theta_sidebond import Ztilde, lam
sys.path.insert(0, 'research/r2365')
from rnode_rate import ztilde_coeffs

LAMS = [2, 3, 5, 10, 20]


def kcore2(n, edges):
    """剥度 <=1 顶点, 返回 (保留顶点重标号后的边表, n_c, 被删数)."""
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    deg = [len(adj[i]) for i in range(n)]
    from collections import deque
    q = deque(i for i in range(n) if deg[i] <= 1)
    removed = [False]*n
    while q:
        v = q.popleft()
        if removed[v] or deg[v] > 1:
            continue
        removed[v] = True
        for u in list(adj[v]):
            if not removed[u]:
                adj[u].discard(v); deg[u] -= 1
                if deg[u] <= 1:
                    q.append(u)
    keep = [i for i in range(n) if not removed[i]]
    idx = {v: k for k, v in enumerate(keep)}
    E2 = [(idx[a], idx[b]) for a, b in edges if (not removed[a]) and (not removed[b])]
    return E2, len(keep), n-len(keep)


def one(args):
    c, n, seed, lv = args
    rng = np.random.default_rng(seed)
    p = c/n
    edges = [(i, j) for i in range(n) for j in range(i+1, n) if rng.random() < p]
    E2, nc, ndel = kcore2(n, edges)
    if nc < 3 or nc > 18:
        return None
    adj = [[] for _ in range(nc)]
    for a, b in E2:
        adj[a].append(b); adj[b].append(a)
    coeffs = ztilde_coeffs(nc, E2)
    Ze = sum(coeffs[k]*lv**k for k in range(nc+1))/lv**nc
    ZB = bp_tree_bethe_Z(adj, float(np.log(lv)), seed=0)
    r = float(np.log(Ze/ZB)/nc)
    # 单环 Perron 参照对照
    T = sp.Matrix([[1,lam,0,0],[1,0,lam,lam],[1,0,lam,lam],[1,0,0,lam]])
    import mpmath as mp
    mp.mp.dps = 30
    co = [1, -(2*lv+1), lv*(lv+1), -lv**2]
    rr = mp.polyroots([mp.mpf(x) for x in co], maxsteps=200, error=False)
    l1 = max(abs(z) for z in rr)
    r_perron = float(mp.log(mp.mpf(Ze)/(l1**nc))/nc)
    return {'c': c, 'n': n, 'seed': seed, 'lv': lv, 'nc': nc,
            'm_c': len(E2), 'r': r, 'r_perron': r_perron,
            'Z': Ze, 'Z_B': ZB, 'Z_over_ZB': Ze/ZB}


def run():
    tasks = []
    for c in [3, 4, 6]:
        for n in [20, 26, 32]:
            for seed in [1, 2, 3]:
                for lv in LAMS:
                    tasks.append((c, n, seed, lv))
    with ProcessPoolExecutor(max_workers=8) as ex:
        res = [x for x in ex.map(one, tasks) if x]
    rep = {'cases': res}
    # 汇总
    agg = {}
    for x in res:
        k = (x['c'], x['lv'])
        agg.setdefault(k, []).append(x)
    summary = {}
    for (c, lv), xs in sorted(agg.items()):
        rs = [x['r'] for x in xs]
        rp = [x['r_perron'] for x in xs]
        summary[f'c{c}_l{lv}'] = {
            'n_cases': len(xs),
            'n_c_range': [min(x['nc'] for x in xs), max(x['nc'] for x in xs)],
            'mean_r': float(np.mean(rs)), 'max_abs_r': float(np.max(np.abs(rs))),
            'min_r': float(np.min(rs)), 'max_r': float(np.max(rs)),
            'n_positive_r': sum(1 for r in rs if r > 0),
            'mean_r_perron': float(np.mean(rp)),
            'sign_disagree_count': sum(1 for a, b in zip(rs, rp)
                                      if np.sign(a) != np.sign(b)),
            'mean_Z_over_ZB': float(np.mean([x['Z_over_ZB'] for x in xs])),
        }
    rep['summary'] = summary
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2366_er_core_bethe.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for k, v in rep['summary'].items():
        print('%-12s cases=%-3d nc=[%d,%d] mean_r=%+.5f max|r|=%.5f pos=%d/%d  mean_r_perron=%+.5f disagree=%d' %
              (k, v['n_cases'], v['n_c_range'][0], v['n_c_range'][1],
               v['mean_r'], v['max_abs_r'], v['n_positive_r'], v['n_cases'],
               v['mean_r_perron'], v['sign_disagree_count']))
    print('saved', out)
