# -*- coding: utf-8 -*-
"""R2440 对抗门：极值族（v 几乎分离、c 最小）图上的加边单调性"""
import itertools
import json
import os
import random

OUT = os.path.join("decycling_results", "finiten", "r2440_monotone_adversarial.json")


def forests_lab(n, edges):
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


def tc_poly(fl, u, v, w):
    deg = max(k for (_, k) in fl)
    P = [[0] * (deg + 1) for _ in range(5)]
    for (lab, k) in fl:
        cu, cv, cw = lab[u], lab[v], lab[w]
        cl = 4 if cu == cv == cw else 1 if cu == cv else 2 if cv == cw else 3 if cu == cw else 0
        P[cl][k] += 1
    n_, A, B, C, E = P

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
    o = [(t1[i] if i < len(t1) else 0) - (t2[i] if i < len(t2) else 0) + (t3[i] if i < len(t3) else 0)
         for i in range(L)]
    while o and o[-1] == 0:
        o.pop()
    return o


def main():
    graphs = [
        (7, [(0, 1), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (2, 4), (3, 5), (5, 6)]),
        (7, [(0, 2), (0, 3), (0, 4), (0, 6), (1, 2), (1, 3), (2, 3), (3, 4), (3, 5), (3, 6), (5, 6)]),
        (6, [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 5), (2, 3), (2, 5), (3, 4)]),
        (8, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 7), (2, 3), (2, 5), (3, 5), (3, 6), (5, 6)]),
        (6, [(i, j) for i in range(6) for j in range(i + 1, 6)]),
    ]
    tot = 0
    viol = []
    for (n, es) in graphs:
        pairs = list(itertools.combinations(range(n), 2))
        rest = [p for p in pairs if p not in es]
        fl0 = forests_lab(n, es)
        for add in rest:
            fl1 = forests_lab(n, es + [add])
            for (u, v, w) in itertools.permutations(range(n), 3):
                p0 = tc_poly(fl0, u, v, w)
                p1 = tc_poly(fl1, u, v, w)
                L = max(len(p0), len(p1))
                d = [(p1[i] if i < len(p1) else 0) - (p0[i] if i < len(p0) else 0) for i in range(L)]
                tot += 1
                if any(x < 0 for x in d):
                    viol.append({"n": n, "edges": es, "add": add, "triple": [u, v, w],
                                 "diff": d})
    res = {"instances": tot, "violations": len(viol), "examples": viol[:3]}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps({"instances": tot, "violations": len(viol)}, ensure_ascii=False))
    if viol:
        print(json.dumps(viol[0], ensure_ascii=False))


if __name__ == "__main__":
    main()
