# -*- coding: utf-8 -*-
"""R2438-A：精确恒等式 T_c = Z*Z_uw - Z^2*Cov(1_{u~v},1_{v~w}) 的门（精确有理）"""
import itertools
import json
import os
import random
from fractions import Fraction as F

OUT = os.path.join("decycling_results", "finiten", "r2438_cov_identity.json")


def class_counts(n, edges, u, v, w, t):
    """返回 [Z1, Z_uv, Z_vw, Z_uw, Z_5]（t 为 Fraction 或有理数）"""
    m = len(edges)
    parent = list(range(n))
    size = [1] * n
    z = [F(0)] * 5

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def cls():
        cu, cv, cw = find(u), find(v), find(w)
        if cu == cv == cw:
            return 4
        if cu == cv:
            return 1
        if cv == cw:
            return 2
        if cu == cw:
            return 3
        return 0

    def dfs(i, k):
        if i == m:
            z[cls()] += F(t) ** k
            return
        dfs(i + 1, k)
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            if size[ra] < size[rb]:
                ra, rb = rb, ra
            parent[rb] = ra
            size[ra] += size[rb]
            dfs(i + 1, k + 1)
            parent[rb] = rb
            size[ra] -= size[rb]

    dfs(0, 0)
    return z


def check(n, edges, u, v, w, t):
    z = class_counts(n, edges, u, v, w, t)
    Z1, a, b, c, e = z
    Z = Z1 + a + b + c + e
    Tc = (a + c) * (b + c) - Z1 * (e - c)
    pA = (a + e) / Z
    pB = (b + e) / Z
    pAB = e / Z
    cov = pAB - pA * pB
    rhs = Z * c - Z * Z * cov
    return Tc, rhs, Tc - rhs


def main():
    rng = random.Random(20261130)
    rows = []
    viol = 0
    cases = []
    for n in (4, 5, 6):
        pairs = list(itertools.combinations(range(n), 2))
        for _ in range(140):
            m = rng.randint(n - 1, min(len(pairs), n + 7))
            edges = rng.sample(pairs, m)
            cases.append((n, edges))
    # 具名图
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    K5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    cases += [(4, K4), (5, K5), (6, K33)]
    for (n, edges) in cases:
        for trip in list(itertools.permutations(range(n), 3))[:6]:
            u, v, w = trip
            for t in (F(1), F(2), F(3, 2), F(5)):
                l, r, d = check(n, edges, u, v, w, t)
                if d != 0:
                    viol += 1
                    rows.append({"n": n, "edges": edges, "triple": trip, "t": str(t),
                                 "lhs": str(l), "rhs": str(r), "diff": str(d)})
    res = {"cases": len(cases), "checks": len(cases) * 6 * 4, "violations": viol,
           "violation_rows": rows[:8]}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "violation_rows"},
                     ensure_ascii=False))
    # 附：K4 与 R1827-A 例子的数值
    for (nm, n, edges, trip, t) in (("K4", 4, K4, (0, 1, 2), F(1)),
                                    ("K5", 5, K5, (0, 1, 2), F(1))):
        l, r, d = check(n, edges, trip[0], trip[1], trip[2], t)
        print(nm, "T_c=", l, "rhs=", r, "diff=", d)


if __name__ == "__main__":
    main()
