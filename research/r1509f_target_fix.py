# -*- coding: utf-8 -*-
"""R1508-F: 修正目标类后的匹配结构。

关键修正（本轮新陈述）：恒等式 $c_{SI}=c_{T1T2}+c_{T1P}+c_{T2P}$ 的目标类必须
按「A 的 together-pair 在序 $ga<gb<ab$ 中更早」取（而非上轮脚本用的 $(P,T1)$ 等）。
由此得到干净的必要条件：
  对任何 (S,I) 染色，B 中连接 $V_g$ 块与 $V_a$ 块的边集非空（B 连通），
  且翻转其中任意一条都落在目标类。

本脚本判决：(a) 该邻域是否给完美匹配；(b) 是否存在规范规则（"离 g 最近"）。
"""
from __future__ import annotations

import itertools
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import RDSU, canon_partition, type_of_partition  # noqa: E402

# 序：ga < gb < ab  （T1=ga, T2=gb, P=ab）
ORDER = {"T1": 0, "T2": 1, "P": 2}
PAIRNAME = {"T1": "ga", "T2": "gb", "P": "ab"}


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


def is_target(tA, tB):
    if tA == "S":
        return False
    return tA in ORDER and tB in ORDER and ORDER[tA] < ORDER[tB]


def analyse(n, edges, g, a, b, verbose=False):
    legit = enum_legit(n, edges)
    S_cls, T_cls = [], []
    for mask, PA, PB in legit:
        tA = type_of_partition(PA, g, a, b)
        tB = type_of_partition(PB, g, a, b)
        if tA == "S" and tB == "I":
            S_cls.append((mask, PA, PB))
        elif is_target(tA, tB):
            T_cls.append((mask, PA, PB))
    key2i = {(m, p, q): i for i, (m, p, q) in enumerate(T_cls)}
    adj = []
    rule_hits = []
    for mask, PA, PB in S_cls:
        cand = []
        for j, (u, v) in enumerate(edges):
            if (mask >> j) & 1:
                continue
            if PA[u] == PA[v]:
                continue
            # 只取 cut(V_g,V_a) 的边
            sg, sa = PA[g], PA[a]
            if {PA[u], PA[v]} != {sg, sa}:
                continue
            nm = mask | (1 << j)
            dA2 = RDSU(n)
            for k, (x, y) in enumerate(edges):
                if (nm >> k) & 1:
                    dA2.union(x, y)
            PA2 = canon_partition(n, dA2)
            dB2 = RDSU(n)
            for k, (x, y) in enumerate(edges):
                if not (nm >> k) & 1:
                    dB2.union(x, y)
            PB2 = canon_partition(n, dB2)
            key = (nm, PA2, PB2)
            if key in key2i:
                cand.append((j, key2i[key]))
        adj.append(cand)
    return S_cls, T_cls, adj


def kuhn(nL, adj_idx):
    matchR = {}

    def go(u, seen):
        for v in adj_idx[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in matchR or go(matchR[v], seen):
                matchR[v] = u
                return True
        return False

    c = 0
    for u in range(nL):
        if go(u, set()):
            c += 1
    return c, matchR


def main():
    import networkx as nx
    cases = [("Q3", 8, list(nx.convert_node_labels_to_integers(nx.hypercube_graph(3)).edges()))]
    for nm, E in [("K33-e", [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4)])]:
        pass
    cases.append(("K33-e", 6, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4)]))
    # 立方图 n=8: 立方体；n=8 的其它 m=12 图
    for name, n, E in cases:
        print(f"\n=== {name} n={n} m={len(E)}")
        for tri in itertools.combinations(range(n), 3):
            S_cls, T_cls, adj = analyse(n, E, *tri)
            if not S_cls:
                continue
            degs = [len(x) for x in adj]
            mt, _ = kuhn(len(S_cls), [[c[1] for c in x] for x in adj])
            print(f"  tri={tri} |S|={len(S_cls):3d} |T|={len(T_cls):3d} degs={sorted(set(degs))} "
                  f"zero={degs.count(0)} match={mt}")


if __name__ == "__main__":
    main()
