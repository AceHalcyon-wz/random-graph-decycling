# -*- coding: utf-8 -*-
"""R1500 探针：split 桶和的对称化结构与紧性普查。

输出：对每个 (U;g,a,b) 打印 S、桶矩阵 c[tA][tB]，并核验恒等式
  2S = c_SI + c_IS - c_T1T2 - c_T2T1 - (c_P,neI + c_neI,P)
"""
from __future__ import annotations
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490e2_big_probe import RollbackDSU  # noqa: E402

TYPES = ("S", "T1", "T2", "P", "I")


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


def eta(ta, tb):
    return (1 if ta == "S" else 0) * (1 if tb == "I" else 0) \
        - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0) \
        - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0))


def solve_full(n, edges, g, a, b):
    edges = [(u, v) for (u, v) in edges if u != v]
    m = len(edges)
    dA, dB = RollbackDSU(n), RollbackDSU(n)
    C = {t: {s: 0 for s in TYPES} for t in TYPES}
    tot = [0]

    def dfs(i):
        if i == m:
            ta, tb = typ(dA, g, a, b), typ(dB, g, a, b)
            C[ta][tb] += 1
            tot[0] += eta(ta, tb)
            return
        u, v = edges[i]
        sA = dA.snapshot()
        if dA.union(u, v):
            dfs(i + 1)
        dA.rollback(sA)
        sB = dB.snapshot()
        if dB.union(u, v):
            dfs(i + 1)
        dB.rollback(sB)

    dfs(0)
    return tot[0], C


def check_identity(C):
    c = lambda t, s: C[t][s]
    lhs = 2 * sum(c(t, s) * eta(t, s) for t in TYPES for s in TYPES)
    neI = ("S", "T1", "T2", "P")
    rhs = (c("S", "I") + c("I", "S") - c("T1", "T2") - c("T2", "T1")
           - sum(c("P", s) + c(s, "P") for s in neI))
    return lhs, rhs


def main():
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    K4e = K4[:-1]
    K5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    K5m2 = K5[:-2]
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
           (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    W4 = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]
    cases = [("K4", 4, K4), ("K4-e", 4, K4e), ("K5", 5, K5), ("K5-2e", 5, K5m2),
             ("K33", 6, K33), ("W4", 5, W4), ("Petersen", 10, Pet)]
    for name, n, E in cases:
        rows = []
        for tri in itertools.combinations(range(n), 3):
            S, C = solve_full(n, E, *tri)
            lhs, rhs = check_identity(C)
            assert lhs == rhs, (name, tri, lhs, rhs)
            rows.append((S, tri, C))
        Smin = min(r[0] for r in rows)
        Smax = max(r[0] for r in rows)
        zeros = sum(1 for r in rows if r[0] == 0)
        print(f"\n=== {name}  n={n} m={len(E)}  #tri={len(rows)}  S range [{Smin},{Smax}]  zeros={zeros}")
        for S, tri, C in rows[:3]:
            print(f"  tri={tri} S={S}")
            for t in TYPES:
                print("    ", t, {s: C[t][s] for s in TYPES if C[t][s]})


if __name__ == "__main__":
    main()
