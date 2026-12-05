# -*- coding: utf-8 -*-
"""R1501-A：L1/L2 归约的**桶级**恒等式判决。

L1（非终端叶 v，关联边 e）: c(U) = 2*c(U-e)
L2（非终端 2 价 v，邻居 x,y）: c(U) = c(U^*) + 2*c(U-v)
其中 c 为 25 桶计数向量。
"""
from __future__ import annotations
import itertools
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1500_paths import enum_colorings  # noqa: E402


def bucket(n, E, g, a, b):
    C = Counter()
    for (A, B, ta, tb) in enum_colorings(n, list(E), g, a, b):
        C[(ta, tb)] += 1
    return C


def relabel(n, E, keep_terms):
    used = sorted({x for e in E for x in e} | set(keep_terms))
    ren = {x: i for i, x in enumerate(used)}
    E2 = [(min(ren[x], ren[y]), max(ren[x], ren[y])) for (x, y) in E]
    return len(used), E2, [ren[t] for t in keep_terms]


def deg_of(n, E):
    d = Counter()
    for u, v in E:
        d[u] += 1
        d[v] += 1
    return d


def main():
    rng = random.Random(1501)
    ok1 = bad1 = ok2 = bad2 = 0
    ex1, ex2 = [], []
    for _ in range(400):
        n = rng.randint(5, 7)
        ap = list(itertools.combinations(range(n), 2))
        m = rng.randint(n, min(len(ap), 2 * n - 3))
        E = rng.sample(ap, m)
        terms = rng.sample(range(n), 3)
        d = deg_of(n, E)
        MB = bucket(n, E, *terms)
        # --- L1: 非终端叶
        leaf = next((v for v in range(n) if d[v] == 1 and v not in terms), None)
        if leaf is not None:
            e = next(e for e in E if leaf in e)
            E1 = [x for x in E if x != e]
            n1, E1b, t1 = relabel(n, E1, terms)
            MB1 = bucket(n1, E1b, *t1)
            pred = Counter({k: 2 * c for k, c in MB1.items()})
            if pred == MB:
                ok1 += 1
            else:
                bad1 += 1
                if len(ex1) < 3:
                    diff = {k: (MB[k], pred[k]) for k in set(MB) | set(pred) if MB[k] != pred[k]}
                    ex1.append((n, E, leaf, terms, diff))
        # --- L2: 非终端 2 价
        v2 = next((v for v in range(n) if d[v] == 2 and v not in terms), None)
        if v2 is not None:
            nb = sorted((e[1] if e[0] == v2 else e[0]) for e in E if v2 in e)
            if len(nb) == 2 and nb[0] != nb[1]:
                # U^*
                E_s = [(x, y) for (x, y) in E if v2 not in (x, y)] + [(nb[0], nb[1])]
                n1, E1b, t1 = relabel(n, E_s, terms)
                MB1 = bucket(n1, E1b, *t1)
                # U-v
                E_d = [(x, y) for (x, y) in E if v2 not in (x, y)]
                n2, E2b, t2 = relabel(n, E_d, terms)
                MB2 = bucket(n2, E2b, *t2)
                pred = Counter()
                for k, c in MB1.items():
                    pred[k] += c
                for k, c in MB2.items():
                    pred[k] += 2 * c
                if pred == MB:
                    ok2 += 1
                else:
                    bad2 += 1
                    if len(ex2) < 3:
                        diff = {k: (MB[k], pred[k]) for k in set(MB) | set(pred) if MB[k] != pred[k]}
                        ex2.append((n, E, v2, terms, diff))
    print(f"L1 bucket: ok={ok1} bad={bad1}")
    for e in ex1:
        print("   L1ex", e)
    print(f"L2 bucket: ok={ok2} bad={bad2}")
    for e in ex2:
        print("   L2ex", e)


if __name__ == "__main__":
    main()
