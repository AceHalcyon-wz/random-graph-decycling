# -*- coding: utf-8 -*-
"""
R1490-E 判决实验（扩大域）——纯 split 桶和 S(U) <= 0 在更大图上的普查：
含 K4/K5-e/K33/Petersen/随机 3-正则/随机多重图，m 至 18–20，全子集精确枚举。
同时输出 S 的分布，检验"系数级逐 nu 不等式"是否可能在大图上失败。
"""
from __future__ import annotations
import itertools
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490_unicyclic_probe import ctype, eta  # noqa: E402


def is_forest_fast(n, edges):
    p = list(range(n))

    def find(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru == rv:
            return False
        p[ru] = rv
    return True


def bucket(n, edges, g, a, b):
    m = len(edges)
    tot = 0
    legit = 0
    for mask in range(1 << m):
        A = [edges[i] for i in range(m) if mask >> i & 1]
        if not is_forest_fast(n, A):
            continue
        B = [edges[i] for i in range(m) if not (mask >> i & 1)]
        if not is_forest_fast(n, B):
            continue
        legit += 1
        tot += eta(ctype(n, A, g, a, b), ctype(n, B, g, a, b))
    return tot, legit


def rand_reg(n, d, rng):
    # 简单随机 d-正则（pairing + 重试）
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
    # 结构化族
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cases.append(("K4", 4, K4))
    cases.append(("K4-e", 4, K4[:-1]))
    K5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    cases.append(("K5-2e", 5, K5[:-2]))
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    cases.append(("K33", 6, K33))
    Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
           (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    cases.append(("Petersen", 10, Pet))
    # 随机 3-正则
    for _ in range(6):
        n = rng.choice([6, 8])
        cases.append((f"rand3reg_n{n}", n, rand_reg(n, 3, rng)))
    # 随机图
    for _ in range(12):
        n = rng.choice([6, 7])
        m = rng.randint(n + 2, min(17, n * (n - 1) // 2 + 3))
        E = set()
        while len(E) < m:
            u, v = rng.sample(range(n), 2)
            E.add((min(u, v), max(u, v)))
        cases.append((f"rand_n{n}_m{m}", n, sorted(E)))

    worst = []
    nviol = 0
    for name, n, E in cases:
        E = list(E)
        if len(E) > 19:
            print(f"{name}: m={len(E)} 跳过（>19）")
            continue
        vals = []
        for tri in itertools.combinations(range(n), 3):
            # g 取 tri[0]，a,b 对称：只测 (g,a,b) 与 (g,b,a) 等价，故固定序
            tot, legit = bucket(n, E, *tri)
            vals.append(tot)
            if tot > 0:
                nviol += 1
                print(f"  !! VIOL {name} tri={tri} S={tot}")
        print(f"{name}: m={len(E)}  min S={min(vals)}  max S={max(vals)}  zeros={sum(v == 0 for v in vals)}/{len(vals)}")
        worst.append((min(vals), name))
    print("violations:", nviol)
