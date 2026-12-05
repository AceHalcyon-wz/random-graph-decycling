# -*- coding: utf-8 -*-
"""R1500-B：检验 split 桶恒等式
  (I1) c[S][I] = c[P][T1] + c[P][T2] + c[T1][T2]
  (I2) S = -(c[P][S] + c[P][P])
在随机简单图 / 多重图 / 全部终端三元组上的判决。
"""
from __future__ import annotations
import itertools
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1500_split_sym import solve_full, TYPES  # noqa: E402


def check(n, E, tri):
    S, C = solve_full(n, E, *tri)
    lhs = C["S"]["I"]
    rhs = C["P"]["T1"] + C["P"]["T2"] + C["T1"]["T2"]
    pred = -(C["P"]["S"] + C["P"]["P"])
    return S, lhs, rhs, pred


def main():
    rng = random.Random(20261017)
    bad1 = bad2 = tot = 0
    examples = []
    # 1) 随机简单图
    for _ in range(120):
        n = rng.randint(4, 8)
        mmax = n * (n - 1) // 2
        m = rng.randint(n - 1, min(mmax, 2 * n - 1))
        E = set()
        while len(E) < m:
            u, v = rng.sample(range(n), 2)
            E.add((min(u, v), max(u, v)))
        E = sorted(E)
        tris = list(itertools.combinations(range(n), 3))
        if len(tris) > 12:
            tris = rng.sample(tris, 12)
        for tri in tris:
            S, lhs, rhs, pred = check(n, E, tri)
            tot += 1
            if lhs != rhs:
                bad1 += 1
                if len(examples) < 6:
                    examples.append(("I1", n, E, tri, S, lhs, rhs, pred))
            if S != pred:
                bad2 += 1
                if len(examples) < 6:
                    examples.append(("I2", n, E, tri, S, lhs, rhs, pred))
    # 2) 随机多重图（含平行边）
    for _ in range(80):
        n = rng.randint(3, 6)
        m = rng.randint(n - 1, 2 * n)
        E = []
        for _ in range(m):
            u, v = rng.sample(range(n), 2)
            E.append((min(u, v), max(u, v)))
        tris = list(itertools.permutations(range(n), 3))
        tris = rng.sample(tris, min(10, len(tris)))
        for tri in tris:
            if len(set(tri)) < 3:
                continue
            g, a, b = tri
            S, lhs, rhs, pred = check(n, E, (g, a, b))
            tot += 1
            if lhs != rhs:
                bad1 += 1
                if len(examples) < 6:
                    examples.append(("I1m", n, E, tri, S, lhs, rhs, pred))
            if S != pred:
                bad2 += 1
                if len(examples) < 6:
                    examples.append(("I2m", n, E, tri, S, lhs, rhs, pred))
    print(f"checked={tot}  I1_fail={bad1}  I2_fail={bad2}")
    for e in examples:
        print("  EX", e)


if __name__ == "__main__":
    main()
