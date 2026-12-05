# -*- coding: utf-8 -*-
"""R1508-D: m=2n-4 上「好边」结构普查 —— 为 GAP-60 找规范双射。

对每个 (S,I) 染色（A 三块 $V_g,V_a,V_b$，B 为生成树），
把 B 中跨 A 块的边 e 移入 A。判定：
  e in cut(V_a,V_b)                     -> A'=P, B' in {T1,T2}       GOOD
  e in cut(V_g,V_a) 且 b 在 g-侧          -> A'=T1, B'=T2             GOOD
  e in cut(V_g,V_b) 且 a 在 g-侧          -> A'=T2, B'=T1             GOOD
其余（B'=P）为中性。统计 min |GOOD|、Hall 条件。
"""
from __future__ import annotations

import itertools
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import RDSU, canon_partition, type_of_partition  # noqa: E402


def enum_legit(n, edges):
    m = len(edges)
    dA, dB = RDSU(n), RDSU(n)
    out = []

    def dfs(i, mask):
        if i == m:
            out.append((mask, canon_partition(n, dA), canon_partition(n, dB)))
            return
        u, v = edges[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1, mask | (1 << i))
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1, mask)
        dB.roll(s)

    dfs(0, 0)
    return out


def sides_after_removing(n, edges, maskB, j):
    """B - e_j 的两侧标签（返回 comp label 数组），B 为 maskB 中为 0 的边集。"""
    d = RDSU(n)
    for k, (u, v) in enumerate(edges):
        if (maskB >> k) & 1:
            continue
        if k == j:
            continue
        d.union(u, v)
    return [d.find(v) for v in range(n)]


def analyse(n, edges, g, a, b):
    legit = enum_legit(n, edges)
    S_cls, T_cls = [], defaultdict(list)
    for mask, PA, PB in legit:
        tA = type_of_partition(PA, g, a, b)
        tB = type_of_partition(PB, g, a, b)
        if tA == "S" and tB == "I":
            S_cls.append((mask, PA, PB))
        elif (tA, tB) in (("P", "T1"), ("P", "T2"), ("T1", "T2")):
            T_cls[(mask, PA, PB)].append(tA + tB)
    goods = []
    for mask, PA, PB in S_cls:
        cross = []
        for j, (u, v) in enumerate(edges):
            if (mask >> j) & 1:
                continue  # A 边
            if PA[u] == PA[v]:
                continue  # B 内部边
            cross.append(j)
        gd = []
        for j in cross:
            u, v = edges[j]
            la, lb = PA[u], PA[v]
            lab = {g: PA[g], a: PA[a], b: PA[b]}
            if {la, lb} == {lab[a], lab[b]}:
                gd.append(j)
            elif {la, lb} == {lab[g], lab[a]}:
                sid = sides_after_removing(n, edges, mask, j)
                if sid[b] == sid[g]:
                    gd.append(j)
            elif {la, lb} == {lab[g], lab[b]}:
                sid = sides_after_removing(n, edges, mask, j)
                if sid[a] == sid[g]:
                    gd.append(j)
        goods.append((len(cross), len(gd), gd, mask))
    return S_cls, T_cls, goods


def report(name, n, edges, triples=None):
    print(f"\n=== {name} n={n} m={len(edges)}")
    for tri in (triples or itertools.combinations(range(n), 3)):
        S_cls, T_cls, goods = analyse(n, edges, *tri)
        if not S_cls:
            continue
        degs = [x[1] for x in goods]
        crossn = [x[0] for x in goods]
        print(f"  tri={tri} |S|={len(S_cls):3d} |T|={len(T_cls):3d} "
              f"|GOOD| min/mean/max = {min(degs)}/{sum(degs)/len(degs):.2f}/{max(degs)}  "
              f"zero={sum(1 for d in degs if d==0)}  "
              f"#cross min/max = {min(crossn)}/{max(crossn)}")


def main():
    import networkx as nx
    Q3 = nx.convert_node_labels_to_integers(nx.hypercube_graph(3))
    report("Q3", 8, list(Q3.edges()))
    # K33 - e : n=6, m=8 = 2n-4
    E = [(i, 3 + j) for i in range(3) for j in range(3)][:-1]
    report("K33-e", 6, E)
    # C4 + 2 chords: n=4, m=6 > 2n-4 -> skip
    # 三棱柱 + 一条对角: n=6, m=10 (2n-4=8) skip
    # 梯 L4: n=8, m=10 <12
    # 立方图减一边 m=11 <12
    # K_{2,2,2}: n=6, m=12
    # 双三角 + 桥 ...
    # 4-正则 n=6 m=12
    K6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    report("K6-3", 6, K6[:12])  # 任意 12 边


if __name__ == "__main__":
    main()
