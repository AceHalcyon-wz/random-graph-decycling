#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
research/r2465/petersen_vs_prism.py

判定 R2455-A(i) 的「Petersen 44 个非零三元组」是否实为五棱柱（C_5 x K_2，10 点 15 边 3-连通）。
"""
import sys, os, itertools
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from series_expansion import tau


def cubic10_list():
    """列出 10 点 15 边 3-正则连通图的若干代表：Petersen、五棱柱、Möbius-Kantor 变体"""
    out = {}
    # Petersen
    e = [(i, (i + 1) % 5) for i in range(5)]
    e += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    e += [(i, 5 + i) for i in range(5)]
    out['Petersen'] = e
    # 五棱柱 C5 x K2
    e = [(i, (i + 1) % 5) for i in range(5)]
    e += [(5 + i, 5 + (i + 1) % 5) for i in range(5)]
    e += [(i, 5 + i) for i in range(5)]
    out['PentPrism'] = e
    # Möbius 梯（10 点）：圈 0..9 加对边 (i, i+5)
    e = [(i, (i + 1) % 10) for i in range(10)]
    e += [(i, i + 5) for i in range(5)]
    out['Mobius10'] = e
    # 10 点 3-正则：两个 K4 沿完美匹配连（3-连通？）
    e = []
    for base in (0, 5):
        for a in range(4):
            for b in range(a + 1, 4):
                e.append((base + a, base + b))
    for a in range(4):
        e.append((a, 5 + a))
    out['TwoK4matched'] = e
    return out


def girth(nv, edges):
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(nv))
    G.add_edges_from(edges)
    try:
        return nx.girth(G)
    except Exception:
        return None


def main():
    for name, edges in cubic10_list().items():
        nv = 10
        deg = [0] * nv
        for (a, b) in edges:
            deg[a] += 1
            deg[b] += 1
        vals = defaultdict(int)
        nz_un = set()
        for terms in itertools.permutations(range(nv), 3):
            t, _, _ = tau(nv, edges, terms, 'A')
            if t != 0:
                vals[t] += 1
                nz_un.add(tuple(sorted(terms)))
        print('  %s：边数 %d 度序列 %s 围长 %s 非零有序 %d 非零无序 %d 取值 %s'
              % (name, len(edges), sorted(set(deg)), girth(nv, edges),
                 sum(vals.values()), len(nz_un), dict(sorted(vals.items()))), flush=True)


if __name__ == '__main__':
    main()
