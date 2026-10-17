# -*- coding: utf-8 -*-
"""R1490-F：类型计数矩阵 N[type(A)][type(Abar)] 的精确读数，找可配对的结构。"""
from __future__ import annotations
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490_unicyclic_probe import ctype, eta  # noqa: E402
from r1490e2_big_probe import RollbackDSU  # noqa: E402

TYPES = ["S", "T1", "T2", "P", "I"]


def table(n, edges, g, a, b):
    m = len(edges)
    dA, dB = RollbackDSU(n), RollbackDSU(n)
    cnt = Counter()
    tot = [0]

    def typ(dsu):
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

    def dfs(i):
        if i == m:
            ta, tb = typ(dA), typ(dB)
            cnt[(ta, tb)] += 1
            tot[0] += eta(ta, tb)
            return
        u, v = edges[i]
        s = dA.snapshot()
        if dA.union(u, v):
            dfs(i + 1)
        dA.rollback(s)
        s = dB.snapshot()
        if dB.union(u, v):
            dfs(i + 1)
        dB.rollback(s)

    dfs(0)
    return cnt, tot[0]


def show(name, n, E, g, a, b):
    cnt, S = table(n, E, g, a, b)
    print(f"--- {name} (g,a,b)=({g},{a},{b}) S={S} ---")
    print("        " + "".join(f"{t:>6}" for t in TYPES))
    for r in TYPES:
        row = [cnt.get((r, c), 0) for c in TYPES]
        print(f"{r:>6}  " + "".join(f"{v:>6}" for v in row))
    print()


if __name__ == "__main__":
    show("path 0-2-1", 3, [(0, 2), (2, 1)], 0, 1, 2)
    show("C5 (2,1,2)", 5, [(i, (i + 1) % 5) for i in range(5)], 0, 2, 3)
    show("C6 (2,2,2)", 6, [(i, (i + 1) % 6) for i in range(6)], 0, 2, 4)
    show("C6 (2,1,3)", 6, [(i, (i + 1) % 6) for i in range(6)], 0, 2, 3)
    Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
           (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    show("Petersen", 10, Pet, 0, 2, 3)
