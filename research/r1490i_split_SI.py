# -*- coding: utf-8 -*-
"""
R1490-I：把 (S,I) 配置按"a-b 臂翻转是否合法"分拆，并对照 N[P,S]、N[T1,T2]：
检验是否存在精确分拆恒等式（flippable = N[P,S]？nonflip = N[T1,T2]？）。
"""
from __future__ import annotations
import itertools
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490e2_big_probe import RollbackDSU  # noqa: E402


def typ(dsu, g, a, b):
    x = dsu.find(g) == dsu.find(a)
    y = dsu.find(g) == dsu.find(b)
    z = dsu.find(a) == dsu.find(b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def analyze(n, edges, g, a, b):
    m = len(edges)
    dA, dB = RollbackDSU(n), RollbackDSU(n)
    res = Counter()

    def dfs(i, selA, selB):
        if i == m:
            ta, tb = typ(dA, g, a, b), typ(dB, g, a, b)
            if (ta, tb) != ("S", "I"):
                res[(ta, tb)] += 1
                return
            # a-b 路径在 Abar 中：BFS
            adj = [[] for _ in range(n)]
            for j in selB:
                u, v = edges[j]
                adj[u].append((v, j))
                adj[v].append((u, j))
            par = {a: (None, None)}
            stack = [a]
            while stack:
                u = stack.pop()
                for v, j in adj[u]:
                    if v not in par:
                        par[v] = (u, j)
                        stack.append(v)
            if b not in par:
                res["S,I__no_ab_path"] += 1
                return
            path = []
            cur = b
            while par[cur][0] is not None:
                u, j = par[cur]
                path.append(j)
                cur = u
            # 翻转：把 path 上的边从 B 移到 A；检查 A 是否仍森林
            dA2 = RollbackDSU(n)
            # 重建 A + path
            ok = True
            for j in list(selA) + path:
                u, v = edges[j]
                if not dA2.union(u, v):
                    ok = False
                    break
            res["S,I__flip_legal" if ok else "S,I__flip_illegal"] += 1
            return
        u, v = edges[i]
        s = dA.snapshot()
        if dA.union(u, v):
            selA.append(i)
            dfs(i + 1, selA, selB)
            selA.pop()
        dA.rollback(s)
        s = dB.snapshot()
        if dB.union(u, v):
            selB.append(i)
            dfs(i + 1, selA, selB)
            selB.pop()
        dB.rollback(s)

    dfs(0, [], [])
    return res


def show(name, n, E, g, a, b):
    r = analyze(n, E, g, a, b)
    print(f"--- {name} ({g},{a},{b}) ---")
    for k in sorted(r, key=str):
        print(f"   {k}: {r[k]}")
    PS = r.get(("P", "S"), 0)
    T1T2 = r.get(("T1", "T2"), 0)
    print(f"   N[P,S]={PS}  N[T1,T2]={T1T2}  flip={r.get('S,I__flip_legal',0)} "
          f"nonflip={r.get('S,I__flip_illegal',0)} noPath={r.get('S,I__no_ab_path',0)}")


if __name__ == "__main__":
    show("C6(2,2,2)", 6, [(i, (i + 1) % 6) for i in range(6)], 0, 2, 4)
    show("C6(2,1,3)", 6, [(i, (i + 1) % 6) for i in range(6)], 0, 2, 3)
    Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
           (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    show("Petersen", 10, Pet, 0, 2, 3)
