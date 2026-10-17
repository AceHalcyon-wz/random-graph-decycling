# -*- coding: utf-8 -*-
"""
R1490-K：收尾验证
 (a) n<=5 全图（全部 1024 图）× 全部三元组：S(U) <= 0 穷举；
 (b) L3 平行对归约（非终端 u,v）：S(U) = 2*S(U/uv)；
 (c) 环闭式 -(2^p-2)(2^r-2) 与暴力对表（k<=9 全弧长）。
"""
from __future__ import annotations
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490e2_big_probe import solve  # noqa: E402


def all_graphs(n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(pairs)):
        yield [pairs[i] for i in range(len(pairs)) if mask >> i & 1]


def part_a():
    viol = 0
    tested = 0
    for n in range(3, 6):
        for E in all_graphs(n):
            for tri in itertools.combinations(range(n), 3):
                S, _ = solve(n, E, *tri)
                tested += 1
                if S > 0:
                    viol += 1
                    print("VIOL", n, E, tri, S)
    print(f"(a) exhaustive n<=5: tested={tested} viol={viol}")


def part_b():
    import random
    rng = random.Random(5)
    bad = tested = 0
    for _ in range(300):
        n = rng.randint(4, 6)
        E = [(0, 1), (0, 1)]
        extra = set()
        while len(extra) < rng.randint(2, 5):
            u, v = rng.sample(range(n), 2)
            extra.add((min(u, v), max(u, v)))
        E += sorted(extra)
        if sum(1 for (u, v) in E if {u, v} == {0, 1}) != 2:
            continue
        g, a, b = rng.sample(range(2, n), 3) if n >= 5 else (None, None, None)
        if g is None:
            continue
        S0, _ = solve(n, E, g, a, b)
        mp = {i: i for i in range(n)}
        mp[1] = 0
        Uc = []
        for (u, v) in E:
            if {u, v} == {0, 1}:
                continue
            uu, vv = mp[u], mp[v]
            if uu != vv:
                Uc.append((min(uu, vv), max(uu, vv)))
        used = sorted({x for e in Uc for x in e})
        if not all(x in used for x in (mp[g], mp[a], mp[b])):
            continue
        ren = {x: i for i, x in enumerate(used)}
        Uc2 = [(ren[u], ren[v]) for (u, v) in Uc]
        Sc, _ = solve(len(used), Uc2, ren[mp[g]], ren[mp[a]], ren[mp[b]])
        tested += 1
        if S0 != 2 * Sc:
            bad += 1
            print("L3 FAIL", n, E, (g, a, b), S0, 2 * Sc)
    print(f"(b) L3: tested={tested} fail={bad}")


def part_c():
    bad = 0
    for k in range(3, 10):
        C = [(i, (i + 1) % k) for i in range(k)]
        for p in range(1, k):
            for q in range(1, k - p):
                r = k - p - q
                if r < 1:
                    continue
                S, _ = solve(k, C, 0, p, p + q)
                pred = -(2 ** p - 2) * (2 ** r - 2)
                if S != pred:
                    bad += 1
                    print("CYCLE FAIL", k, (p, q, r), S, pred)
    print(f"(c) cycle closed form k<=9: fail={bad}")


if __name__ == "__main__":
    part_c()
    part_b()
    part_a()
