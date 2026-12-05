#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
research/r2465/engine_validation2.py

复核两处归档读数：
(a) R2456-A(iv)「C6 耳(0,2,2) 给至 48」——本引擎给最大值 88。
(b) R2455-A(ii)「theta(2,2,2) 加弦 (1,2) 20 个中 4 个给 64 或 72」——须用其标号
    (分支点 0,5；中位点 1,2,3)。
"""
import sys, os, itertools, random
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from series_expansion import tau


def ear_graph(m, x, y, L):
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


def theta222_R2455():
    """R2452-A/R2455-A 标号：分支点 p=0,q=5；中位点 1,2,3"""
    return 6, [(0, 1), (1, 5), (0, 2), (2, 5), (0, 3), (3, 5)]


def main():
    print('=== (a) C6 耳(0,2,2) 多引擎多标号 ===', flush=True)
    nv, edges = ear_graph(6, 0, 2, 2)
    for eng in ('A', 'B'):
        vals = defaultdict(int)
        for terms in itertools.permutations(range(nv), 3):
            t, _, _ = tau(nv, edges, terms, eng)
            if t != 0:
                vals[t] += 1
        print('  引擎%s：非零 %d 最大 %d 取值 %s'
              % (eng, sum(vals.values()), max(vals) if vals else 0,
                 dict(sorted(vals.items()))), flush=True)
    for trial in range(3):
        perm = list(range(nv))
        random.Random(500 + trial).shuffle(perm)
        e2 = [(perm[a], perm[b]) for (a, b) in edges]
        vals = defaultdict(int)
        for terms in itertools.permutations(range(nv), 3):
            t, _, _ = tau(nv, e2, terms, 'A')
            if t != 0:
                vals[t] += 1
        print('  重标号%d：非零 %d 最大 %d' % (trial, sum(vals.values()),
                                          max(vals) if vals else 0), flush=True)

    print('=== (b) theta(2,2,2) 加弦，按 R2455-A 标号 ===', flush=True)
    nv, edges = theta222_R2455()
    for chord in [(1, 2), (1, 3), (2, 3), (0, 1), (0, 5)]:
        e2 = list(edges) + [chord]
        vals = defaultdict(int)
        nz_un = set()
        for terms in itertools.permutations(range(nv), 3):
            t, _, _ = tau(nv, e2, terms, 'A')
            if t != 0:
                vals[t] += 1
                nz_un.add(tuple(sorted(terms)))
        print('  弦%s：非零有序 %d 非零无序 %d 取值 %s'
              % (chord, sum(vals.values()), len(nz_un), dict(sorted(vals.items()))), flush=True)
    # theta(2,2,2) 本身（对照）
    vals = defaultdict(int)
    for terms in itertools.permutations(range(nv), 3):
        t, _, _ = tau(nv, edges, terms, 'A')
        if t != 0:
            vals[t] += 1
    print('  theta(2,2,2) 本身：非零有序 %d 取值 %s' % (sum(vals.values()), dict(vals)), flush=True)


if __name__ == '__main__':
    main()
