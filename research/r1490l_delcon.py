# -*- coding: utf-8 -*-
"""
R1490-L 判决：删-缩递归不等式  S(U) <= S(U-e) + S(U/e)  ?
（若对某条 e 成立，则配合归纳（U-e、U/e 边数更少）直接得 S<=0。）
支持：终端可重合（收缩后）、收缩产生的环直接丢弃。
"""
from __future__ import annotations
import itertools
import random
import sys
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


def eta(ta, tb):
    return (1 if ta == "S" else 0) * (1 if tb == "I" else 0) \
        - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0) \
        - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0))


def S(n, edges, g, a, b):
    """精确 S（终端可重合；edges 不含自环）。"""
    edges = [(u, v) for (u, v) in edges if u != v]
    m = len(edges)
    dA, dB = RollbackDSU(n), RollbackDSU(n)
    total = [0]

    def dfs(i):
        if i == m:
            total[0] += eta(typ(dA, g, a, b), typ(dB, g, a, b))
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
    return total[0]


def delete_edge(n, edges, i):
    return [e for j, e in enumerate(edges) if j != i]


def contract_edge(n, edges, i, g, a, b):
    u, v = edges[i]
    mp = list(range(n))
    mp[v] = u
    # 重标号
    newE = []
    for j, (x, y) in enumerate(edges):
        if j == i:
            continue
        xx, yy = mp[x], mp[y]
        if xx != yy:
            newE.append((min(xx, yy), max(xx, yy)))
    # 压缩顶点标号
    used = sorted({z for e in newE for z in e} | {mp[g], mp[a], mp[b]})
    ren = {x: k for k, x in enumerate(used)}
    return len(used), [(ren[x], ren[y]) for (x, y) in newE], ren[mp[g]], ren[mp[a]], ren[mp[b]]


if __name__ == "__main__":
    rng = random.Random(2029)
    allbad = 0
    exists_bad = 0
    tested = 0
    for _ in range(200):
        n = rng.randint(4, 6)
        m = rng.randint(3, min(10, n * (n - 1) // 2 + 2))
        E = []
        for _ in range(m):
            u, v = rng.sample(range(n), 2)
            E.append((u, v))
        g, a, b = rng.sample(range(n), 3)
        S0 = S(n, E, g, a, b)
        vals = []
        ok_some = False
        for i in range(len(E)):
            Sd = S(n, delete_edge(n, E, i), g, a, b)
            n2, E2, g2, a2, b2 = contract_edge(n, E, i, g, a, b)
            Sc = S(n2, E2, g2, a2, b2)
            vals.append((Sd, Sc))
            if S0 <= Sd + Sc:
                ok_some = True
            else:
                allbad += 1
        tested += 1
        if not ok_some:
            exists_bad += 1
            if exists_bad <= 5:
                print("NO DC EDGE", n, E, (g, a, b), S0, vals)
    print(f"instances={tested}  edge-level fails={allbad}  instances with no DC edge={exists_bad}")
