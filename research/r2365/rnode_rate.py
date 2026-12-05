# -*- coding: utf-8 -*-
"""
R2365 第三步 · 率级对象: 随机 3-正则 R 结点上 r_R=(1/n)log(Z/Z_B) 的 n-标度

ER 2-核的 SPQR 里 3-连通 R 结点度剖面是截断 Poisson、平均度 ~4.07 (c=3),
故典型 R 结点是稀疏近 3-正则图, 而非 K_n 完全图 (K8 上 BP-Bethe 已判失效).
本脚本判定队首 (1) 的实质问题: 稀疏 R 结点族上是否 limsup r_R <= 0 且 -> 0.

真值 Z(beta) = lam^{-n} Ztilde(lam), Ztilde 由全 2^n 子集 + DSU 定向重数
(R2363-A(i) 双引擎已校准), 纯整数系数累加 (无 sympy 热循环).
Bethe Z_B 由 cavity.py 的 Zhou-2013 BP 给出 (正确口径, R2364-A 已对撞).

判别性 control:
  - 接受: 树上 Z_B=Z (精确); C3 正确口径逐图反例 (Z>Z_B);
  - 拒绝: K8 稠密图的 BP-Bethe 读数 (量级 1e6, 非物理);
  - 拒绝: 单环 Perron 参照 lam1^n (R2348-A(iv) 的口径缺陷).
输出: 每 n 的 r_R 均值/极值/符号, n|r| 是否衰减 (o(1) 判据).
"""
import json, sys, io, itertools
from concurrent.futures import ProcessPoolExecutor
import networkx as nx
import numpy as np

sys.path.insert(0, '.')
from decycling.statphys.cavity import bp_tree_bethe_Z

LAMS = [3, 5, 20]


class DSU:
    __slots__ = ('p', 'sz', 'ee')
    def __init__(self, n):
        self.p = list(range(n)); self.sz = [1]*n; self.ee = [0]*n
    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x
    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            self.ee[rx] += 1
        else:
            if self.sz[rx] < self.sz[ry]:
                rx, ry = ry, rx
            self.p[ry] = rx; self.sz[rx] += self.sz[ry]
            self.ee[rx] += self.ee[ry]


def ztilde_coeffs(n, edges):
    """返回 c_k = sum_{|A|=k} M(A), 纯整数."""
    c = [0]*(n+1)
    m = len(edges)
    for mask in range(1 << n):
        d = DSU(n)
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                d.union(u, v)
        M = 1; seen = set(); ok = True
        for v in range(n):
            if not (mask >> v) & 1:
                continue
            r = d.find(v)
            if r in seen:
                continue
            seen.add(r)
            ex = d.ee[r]
            if ex >= 2:
                ok = False; break
            M *= d.sz[r] if ex == 0 else 2
        if ok:
            c[mask.bit_count()] += M
    return c


def one(args):
    n, seed = args
    g = nx.random_regular_graph(3, n, seed=seed)
    E = [tuple(sorted(e)) for e in g.edges()]
    adj = [[] for _ in range(n)]
    for a, b in E:
        adj[a].append(b); adj[b].append(a)
    c = ztilde_coeffs(n, E)
    out = []
    for lv in LAMS:
        Ze = sum(c[k]*lv**k for k in range(n+1)) / lv**n
        ZB = bp_tree_bethe_Z(adj, float(np.log(lv)), seed=0)
        r = float(np.log(Ze/ZB)/n)
        out.append({'lam': lv, 'Z': Ze, 'Z_B': ZB, 'r': r})
    return [n, seed, len(E), nx.node_connectivity(g), out]


def run():
    tasks = []
    for n in [8, 10, 12, 14, 16, 18]:
        for seed in [1, 2, 3]:
            tasks.append((n, seed))
    with ProcessPoolExecutor(max_workers=8) as ex:
        res = list(ex.map(one, tasks))
    rep = {'cases': res}
    # 按 n 汇总
    agg = {}
    for n, seed, m, k, out in res:
        agg.setdefault(str(n), []).append(out)
    summary = {}
    for n, outs in agg.items():
        for j, lv in enumerate(LAMS):
            rs = [o[j]['r'] for o in outs]
            key = f'{n}_lam{lv}'
            summary[key] = {
                'mean_r': float(np.mean(rs)),
                'max_abs_r': float(np.max(np.abs(rs))),
                'n_times_mean_abs_r': float(int(n)*np.mean(np.abs(rs))),
                'all_signs': [int(np.sign(x)) for x in rs],
                'max_Z_over_ZB': float(max(o[j]['Z']/o[j]['Z_B'] for o in outs)),
            }
    rep['summary'] = summary
    # 判据: n*|r| 是否有界 (o(1) 的证据), 或 |r| 是否随 n 衰减
    decay = {}
    for lv in LAMS:
        ns = sorted(int(n) for n in agg)
        ma = [summary[f'{n}_lam{lv}']['max_abs_r'] for n in ns]
        decay[str(lv)] = {
            'n': ns, 'max_abs_r': ma,
            'ratio_last_first': float(ma[-1]/ma[0]) if ma[0] else None,
            'n_times_max_abs_r': [float(n*x) for n, x in zip(ns, ma)],
        }
    rep['decay'] = decay
    return rep


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    rep = run()
    out = 'decycling_results/finiten/r2365_rnode_rate.json'
    with io.open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for lv in LAMS:
        d = rep['decay'][str(lv)]
        print('lam', lv, 'n', d['n'])
        print('   max|r|', ['%.5g' % x for x in d['max_abs_r']],
              ' ratio_last/first', '%.4g' % d['ratio_last_first'])
        print('   n*max|r|', ['%.4g' % x for x in d['n_times_max_abs_r']])
    print('saved', out)
