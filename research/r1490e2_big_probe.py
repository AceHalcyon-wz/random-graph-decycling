# -*- coding: utf-8 -*-
"""
R1490-E2（提速版）：DFS + 回滚并查集，只枚举"双森林"染色；对每个 (U;g,a,b) 精确求 S。
"""
from __future__ import annotations
import itertools
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490_unicyclic_probe import eta  # noqa: E402


class RollbackDSU:
    __slots__ = ("p", "hist")

    def __init__(self, n):
        self.p = list(range(n))
        self.hist = []

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, u, v):
        ru, rv = self.find(u), self.find(v)
        if ru == rv:
            return False
        self.p[ru] = rv
        self.hist.append((ru, rv))
        return True

    def snapshot(self):
        return len(self.hist)

    def rollback(self, s):
        while len(self.hist) > s:
            ru, rv = self.hist.pop()
            self.p[ru] = ru


def solve(n, edges, g, a, b):
    """返回 (S, #legit)。"""
    m = len(edges)
    dA, dB = RollbackDSU(n), RollbackDSU(n)
    total = [0, 0]

    def types():
        x = dA.find(g) == dA.find(a)
        y = dA.find(g) == dA.find(b)
        z = dA.find(a) == dA.find(b)
        if x and y:
            ta = "I"
        elif x:
            ta = "T1"
        elif y:
            ta = "T2"
        elif z:
            ta = "P"
        else:
            ta = "S"
        x = dB.find(g) == dB.find(a)
        y = dB.find(g) == dB.find(b)
        z = dB.find(a) == dB.find(b)
        if x and y:
            tb = "I"
        elif x:
            tb = "T1"
        elif y:
            tb = "T2"
        elif z:
            tb = "P"
        else:
            tb = "S"
        return ta, tb

    def dfs(i):
        if i == m:
            ta, tb = types()
            total[0] += eta(ta, tb)
            total[1] += 1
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
    return total[0], total[1]


def rand_reg(n, d, rng):
    while True:
        stubs = [v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        E = set()
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or (min(u, v), max(u, v)) in E:
                ok = False
                break
            E.add((min(u, v), max(u, v)))
        if ok:
            return sorted(E)


if __name__ == "__main__":
    rng = random.Random(99)
    cases = []
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cases += [("K4", 4, K4), ("K4-e", 4, K4[:-1])]
    K5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    cases += [("K5-2e", 5, K5[:-2]), ("K5-3e", 5, K5[:-3])]
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    cases.append(("K33", 6, K33))
    Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
           (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    cases.append(("Petersen", 10, Pet))
    for _ in range(5):
        n = rng.choice([6, 8])
        cases.append((f"rand3reg_n{n}", n, rand_reg(n, 3, rng)))
    for _ in range(10):
        n = rng.choice([6, 7, 8])
        m = rng.randint(n + 2, min(18, n * (n - 1) // 2))
        E = set()
        while len(E) < m:
            u, v = rng.sample(range(n), 2)
            E.add((min(u, v), max(u, v)))
        cases.append((f"rand_n{n}_m{m}", n, sorted(E)))

    nviol = 0
    for name, n, E in cases:
        vals = []
        for tri in itertools.combinations(range(n), 3):
            S, legit = solve(n, E, *tri)
            vals.append((S, legit, tri))
            if S > 0:
                nviol += 1
                print(f"  !! VIOL {name} tri={tri} S={S} legit={legit}")
        mn = min(vals)
        mx = max(vals)
        print(f"{name}: n={n} m={len(E)}  minS={mn[0]}@{mn[2]}  maxS={mx[0]}@{mx[2]}  #legit(med)={sorted(v[1] for v in vals)[len(vals)//2]}")
    print("violations:", nviol)
