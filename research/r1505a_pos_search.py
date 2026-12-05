# -*- coding: utf-8 -*-
"""R1505-A：S>0 反例大搜索（判决性）。
随机图 n in [8,11]、m in [n-1, min(2n-4,16)]、随机三终端，精确枚举全部双森林染色。
落盘 JSON：每个 (n,m,seed) 的 minS/maxS/正例计数。
"""
from __future__ import annotations
import itertools
import json
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1500_paths import eta  # noqa: E402


class RBD:
    __slots__ = ("p", "h")

    def __init__(self, n):
        self.p = list(range(n))
        self.h = []

    def find(self, x):
        # 回滚式 DSU：禁路径压缩（D-117）
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, u, v):
        ru, rv = self.find(u), self.find(v)
        if ru == rv:
            return False
        self.p[ru] = rv
        self.h.append((ru, rv))
        return True

    def snap(self):
        return len(self.h)

    def roll(self, s):
        while len(self.h) > s:
            ru, rv = self.h.pop()
            self.p[ru] = ru


def typ(d, g, a, b):
    x = d.find(g) == d.find(a)
    y = d.find(g) == d.find(b)
    z = d.find(a) == d.find(b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def S_exact(n, E, g, a, b):
    E = [tuple(sorted(e)) for e in E]
    m = len(E)
    dA, dB = RBD(n), RBD(n)
    tot = [0]

    def dfs(i):
        if i == m:
            tot[0] += eta(typ(dA, g, a, b), typ(dB, g, a, b))
            return
        u, v = E[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1)
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1)
        dB.roll(s)

    dfs(0)
    return tot[0]


def main():
    rng = random.Random(20261017)
    out = []
    pos = 0
    total = 0
    worst = None
    for trial in range(600):
        n = rng.choice([8, 9, 10])
        mmax = min(len(list(itertools.combinations(range(n), 2))), 2 * n - 4, 16)
        m = rng.randint(n - 1, mmax)
        E = rng.sample(list(itertools.combinations(range(n), 2)), m)
        tris = [tuple(rng.sample(range(n), 3)) for _ in range(4)]
        for tri in tris:
            S = S_exact(n, E, *tri)
            total += 1
            if S > 0:
                pos += 1
                out.append({"n": n, "E": E, "tri": tri, "S": S})
                print("POSITIVE", n, E, tri, S, flush=True)
            if worst is None or S > worst[0]:
                worst = (S, n, E, tri)
        if trial % 50 == 0:
            print(f"trial {trial} total {total} pos {pos} worst {worst}", flush=True)
    Path("decycling_results/finiten/r1505_pos_search.json").parent.mkdir(parents=True, exist_ok=True)
    Path("decycling_results/finiten/r1505_pos_search.json").write_text(
        json.dumps({"total": total, "pos": pos, "cases": out, "worst": worst}, ensure_ascii=False),
        encoding="utf-8")
    print("DONE total", total, "pos", pos, "worst", worst)


if __name__ == "__main__":
    main()
