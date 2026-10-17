# -*- coding: utf-8 -*-
"""
R1490-B 探针 — 一般多重图（含平行边）上纯 split 桶和 S(U;g,a,b) 的符号普查。
判据：S <= 0 ？并同时记录"全子集和"（不施加双森林约束）以比较形态。
"""
from __future__ import annotations
import itertools
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490_unicyclic_probe import ctype, eta, is_forest  # noqa: E402


def bucket_general(n, edges, g, a, b, need_forest=True):
    m = len(edges)
    tot = 0
    full = 0
    legit = 0
    cnt = Counter()
    for mask in range(1 << m):
        A = [edges[i] for i in range(m) if mask >> i & 1]
        B = [edges[i] for i in range(m) if not (mask >> i & 1)]
        tA = ctype(n, A, g, a, b)
        tB = ctype(n, B, g, a, b)
        e = eta(tA, tB)
        full += e
        if need_forest and (not is_forest(n, A) or not is_forest(n, B)):
            continue
        legit += 1
        tot += e
        cnt[(tA, tB)] += 1
    return tot, full, legit, cnt


def rand_multigraph(n, m, rng):
    return [(rng.randrange(n), rng.randrange(n)) for _ in range(m)]


if __name__ == "__main__":
    rng = random.Random(12345)
    worst = []
    viol = 0
    viol_full = 0
    tests = 0
    for trial in range(4000):
        n = rng.randint(3, 6)
        m = rng.randint(3, min(12, n * (n - 1)))
        edges = rand_multigraph(n, m, rng)
        # 去自环（自环永不入森林，且不在 U 型边集内）
        edges = [(u, v) for (u, v) in edges if u != v]
        if len(edges) < 3:
            continue
        g, a, b = rng.sample(range(n), 3)
        tot, full, legit, cnt = bucket_general(n, edges, g, a, b)
        tests += 1
        if tot > 0:
            viol += 1
            worst.append((tot, n, edges, (g, a, b)))
        if full > 0:
            viol_full += 1
    print(f"tests={tests}  viol(legit sum>0)={viol}  viol(full sum>0)={viol_full}")
    for w in worst[:10]:
        print("  VIOL", w)
    # 记录前若干非零负值，看量级
    print("样例枚举完毕")
