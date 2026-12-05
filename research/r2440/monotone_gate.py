# -*- coding: utf-8 -*-
"""R2440 gate：T_c 加边单调性（值级+系数级）穷举 n<=4、抽样 n=5,6、稠密具名图"""
import itertools
import json
import os
import random
from fractions import Fraction as F

OUT = os.path.join("decycling_results", "finiten", "r2440_monotone_gate.json")


def forests_lab(n, edges):
    """返回 [(labels, k)]：全部森林的分量标号与边数"""
    m = len(edges)
    parent = list(range(n))
    size = [1] * n
    out = []

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def labs():
        mp = {}
        r = []
        for v in range(n):
            z = find(v)
            if z not in mp:
                mp[z] = len(mp)
            r.append(mp[z])
        return tuple(r)

    def dfs(i, k):
        if i == m:
            out.append((labs(), k))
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
    return out


def tc_poly_from_forests(fl, u, v, w):
    """返回系数列表 [t^0..]；类 0..4"""
    deg = max(k for (_, k) in fl)
    P = [[0] * (deg + 1) for _ in range(5)]
    for (lab, k) in fl:
        cu, cv, cw = lab[u], lab[v], lab[w]
        if cu == cv == cw:
            cl = 4
        elif cu == cv:
            cl = 1
        elif cv == cw:
            cl = 2
        elif cu == cw:
            cl = 3
        else:
            cl = 0
        P[cl][k] += 1
    return P


def tc_of_P(P):
    n_, A, B, C, E = P
    L = max(len(x) for x in P)
    def conv(x, y):
        r = [0] * (len(x) + len(y) - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b:
                        r[i + j] += a * b
        return r
    t1 = conv([a + c for a, c in zip(A, C)], [b + c for b, c in zip(B, C)])
    t2 = conv(n_, E)
    t3 = conv(n_, C)
    L = max(len(t1), len(t2), len(t3))
    o = [0] * L
    for i in range(L):
        o[i] = (t1[i] if i < len(t1) else 0) - (t2[i] if i < len(t2) else 0) + (t3[i] if i < len(t3) else 0)
    while o and o[-1] == 0:
        o.pop()
    return o


def main():
    rng = random.Random(20261203)
    tot = 0
    violv = []
    violc = []
    inst = 0

    def check(n, es, add, u, v, w):
        nonlocal tot
        fl0 = forests_lab(n, es)
        fl1 = forests_lab(n, es + [add])
        p0 = tc_of_P(tc_poly_from_forests(fl0, u, v, w))
        p1 = tc_of_P(tc_poly_from_forests(fl1, u, v, w))
        L = max(len(p0), len(p1))
        diff = [(p1[i] if i < len(p1) else 0) - (p0[i] if i < len(p0) else 0) for i in range(L)]
        tot += 1
        if any(x < 0 for x in diff):
            violc.append({"n": n, "edges": es, "add": add, "triple": [u, v, w], "diff": diff})
        v0 = sum(x * (2 ** i) for i, x in enumerate(p0))
        v1 = sum(x * (2 ** i) for i, x in enumerate(p1))
        if v1 < v0:
            violv.append({"n": n, "edges": es, "add": add, "triple": [u, v, w], "v0": v0, "v1": v1})

    # n<=4 穷举（全部图、全部加边、全部有序三元组）
    for n in (3, 4):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            es = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            if len(es) < 2:
                continue
            for add in pairs:
                if add in es:
                    continue
                for (u, v, w) in itertools.permutations(range(n), 3):
                    check(n, es, add, u, v, w)
    # n=5 抽样
    pairs5 = list(itertools.combinations(range(5), 2))
    for _ in range(120):
        m = rng.randint(4, 9)
        es = rng.sample(pairs5, m)
        rest = [p for p in pairs5 if p not in es]
        if not rest:
            continue
        add = rng.choice(rest)
        for (u, v, w) in list(itertools.permutations(range(5), 3))[:10]:
            check(5, es, add, u, v, w)
    # 稠密具名图
    named = []
    for n in (5, 6):
        pairs = list(itertools.combinations(range(n), 2))
        full = pairs[:]
        for drop in ([], [pairs[0]], [pairs[0], pairs[-1]]):
            es = [p for p in full if p not in drop]
            rest = [p for p in pairs if p not in es]
            if rest:
                named.append((n, es, rest[0]))
    for (n, es, add) in named:
        for (u, v, w) in list(itertools.permutations(range(n), 3))[:12]:
            check(n, es, add, u, v, w)
    res = {"instances": tot, "viol_value": len(violv), "viol_coeff": len(violc),
           "viol_value_ex": violv[:3], "viol_coeff_ex": violc[:3]}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items()
                      if k not in ("viol_value_ex", "viol_coeff_ex")}, ensure_ascii=False))
    if violc:
        print("COEF", json.dumps(violc[0], ensure_ascii=False))
    if violv:
        print("VAL", json.dumps(violv[0], ensure_ascii=False))


if __name__ == "__main__":
    main()
