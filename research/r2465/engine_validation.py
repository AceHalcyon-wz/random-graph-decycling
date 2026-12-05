#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
research/r2465/engine_validation.py

用归档中更多独立读数校验 tau 引擎，并复核 Petersen 计数修正。
"""
import sys, os, itertools, random
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from series_expansion import tau, cycle, theta, series_reduce


def ear_graph(m, x, y, L):
    """C_m（顶点 0..m-1）加一条端点为 x,y、长 L 的耳"""
    nv = m
    edges = [(i, (i + 1) % m) for i in range(m)]
    if L == 1:
        edges.append((x, y))
        return nv, edges
    chain = [x]
    for _ in range(L - 1):
        chain.append(nv)
        nv += 1
    chain.append(y)
    for j in range(L):
        edges.append((chain[j], chain[j + 1]))
    return nv, edges


def prism():
    """C_3 x K_2：顶点 0,1,2 上圈，3,4,5 下圈，竖边 i-(i+3)"""
    edges = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
    return 6, edges


def petersen_edges():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    return 10, edges


def relabel(nv, edges, perm):
    return [(perm[a], perm[b]) for (a, b) in edges]


def main():
    print('=== 1. R2456-A(iv) 耳族读数 ===', flush=True)
    for (m, x, y, L, label) in [(4, 0, 2, 2, 'C4 耳(0,2,2)'),
                                (4, 0, 1, 2, 'C4 耳(0,1,2)'),
                                (5, 0, 2, 2, 'C5 耳(0,2,2)'),
                                (6, 0, 2, 2, 'C6 耳(0,2,2)'),
                                (4, 0, 2, 1, 'C4 加弦 L=1')]:
        nv, edges = ear_graph(m, x, y, L)
        vals = defaultdict(int)
        ntot = 0
        for terms in itertools.permutations(range(nv), 3):
            t, _, _ = tau(nv, edges, terms, 'A')
            ntot += 1
            if t != 0:
                vals[t] += 1
        print('  %s：nv=%d 有序三元组 %d 非零 %d 取值 %s'
              % (label, nv, ntot, sum(vals.values()), dict(sorted(vals.items()))), flush=True)

    print('=== 2. R2455-A(ii) 三棱柱 ===', flush=True)
    nv, edges = prism()
    nz = 0
    for terms in itertools.permutations(range(nv), 3):
        t, _, _ = tau(nv, edges, terms, 'A')
        if t != 0:
            nz += 1
    print('  三棱柱 nv=%d 边=%d：非零有序三元组 %d（R2455-A：全部 20 个无序三元组为 0）'
          % (nv, len(edges), nz), flush=True)

    print('=== 3. R2455-A(ii) theta(2,2,2) 加弦 (1,2) ===', flush=True)
    nv, edges, pos = theta(2, 2, 2)
    # theta(2,2,2)：顶点 0=s,1=t,2,3,4 为三条路内部点；加弦 (1,2) 即 t-路径0内部点
    edges2 = list(edges) + [(1, 2)]
    nv2 = nv
    vals = defaultdict(int)
    for terms in itertools.permutations(range(nv2), 3):
        t, _, _ = tau(nv2, edges2, terms, 'A')
        if t != 0:
            vals[t] += 1
    print('  theta(2,2,2)+弦(1,2)：非零有序三元组 %d 取值 %s'
          % (sum(vals.values()), dict(sorted(vals.items()))), flush=True)

    print('=== 4. Petersen 计数（多标号交叉） ===', flush=True)
    nv, edges = petersen_edges()
    for trial in range(4):
        perm = list(range(nv))
        random.Random(1000 + trial).shuffle(perm)
        e2 = relabel(nv, edges, perm)
        vals = defaultdict(int)
        nz_un = set()
        for terms in itertools.permutations(range(nv), 3):
            t, _, _ = tau(nv, e2, terms, 'A')
            if t != 0:
                vals[t] += 1
                nz_un.add(tuple(sorted(terms)))
        print('  重标号 %d：非零有序 %d 取值 %s 非零无序三元组 %d'
              % (trial, sum(vals.values()), dict(sorted(vals.items())), len(nz_un)), flush=True)
    # 引擎 B 交叉
    vals = defaultdict(int)
    nz_un = set()
    for terms in itertools.permutations(range(nv), 3):
        t, _, _ = tau(nv, edges, terms, 'B')
        if t != 0:
            vals[t] += 1
            nz_un.add(tuple(sorted(terms)))
    print('  引擎B：非零有序 %d 取值 %s 非零无序三元组 %d'
          % (sum(vals.values()), dict(sorted(vals.items())), len(nz_un)), flush=True)

    print('=== 5. Petersen 的骨架（串约化）诊断 ===', flush=True)
    # Petersen 是 3-正则，全部非终端度 3 => 串约化后骨架 = 自身
    for terms in [(0, 1, 5), (0, 2, 6), (0, 1, 2)]:
        snv, sedges, slen, sterms, _ = series_reduce(nv, edges, terms)
        print('  终端 %s：骨架 nv=%d 边数 %d 段长全 1? %s'
              % (terms, snv, len(sedges), all(x == 1 for x in slen)), flush=True)


if __name__ == '__main__':
    main()
