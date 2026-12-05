# -*- coding: utf-8 -*-
"""R2437-A 补二：rho 的极值族定位（恒等式证书必须取等的族）"""
import itertools
import json
import os
import random

OUT = os.path.join("decycling_results", "finiten", "r2437_extremal_rho.json")


def forests_of(n, edges):
    m = len(edges)
    parent = list(range(n))
    size = [1] * n
    out = []

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def canon():
        lab = {}
        res = []
        for v in range(n):
            r = find(v)
            if r not in lab:
                lab[r] = len(lab)
            res.append(lab[r])
        return tuple(res)

    def dfs(i):
        if i == m:
            out.append(canon())
            return
        dfs(i + 1)
        u, v = edges[i]
        ru, rv = find(u), find(v)
        if ru != rv:
            if size[ru] < size[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            size[ru] += size[rv]
            dfs(i + 1)
            parent[rv] = rv
            size[ru] -= size[rv]

    dfs(0)
    return out


def main():
    rng = random.Random(20261128)
    best = []
    def consider(n, edges, u, v, w, hist):
        z = [0] * 5
        for part, cnt in hist.items():
            cu, cv, cw = part[u], part[v], part[w]
            if cu == cv == cw:
                z[4] += cnt
            elif cu == cv:
                z[1] += cnt
            elif cv == cw:
                z[2] += cnt
            elif cu == cw:
                z[3] += cnt
            else:
                z[0] += cnt
        n_, a, b, c, e = z
        num = n_ * (e - c)
        den = (a + c) * (b + c)
        if den <= 0 or num <= 0:
            return
        rho = num / den
        best.append((rho, n, tuple(sorted(edges)), (u, v, w), tuple(z),
                     (a + c) * (b + c) - num))

    for n in (3, 4, 5):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            fl = forests_of(n, edges)
            hist = {}
            for part in fl:
                hist[part] = hist.get(part, 0) + 1
            for (u, v, w) in itertools.permutations(range(n), 3):
                consider(n, edges, u, v, w, hist)
    for n, trials, mmax in ((6, 400, 15), (7, 60, 13)):
        pairs = list(itertools.combinations(range(n), 2))
        for _ in range(trials):
            m = rng.randint(5, mmax)
            edges = rng.sample(pairs, m)
            fl = forests_of(n, edges)
            hist = {}
            for part in fl:
                hist[part] = hist.get(part, 0) + 1
            for (u, v, w) in itertools.permutations(range(n), 3):
                consider(n, edges, u, v, w, hist)

    best.sort(key=lambda t: -t[0])
    top = []
    seen = set()
    for (rho, n, edges, trip, z, Tc) in best:
        key = (n, z)
        if key in seen:
            continue
        seen.add(key)
        top.append({"rho": round(rho, 8), "n": n, "edges": list(edges), "triple": trip,
                    "z": list(z), "Tc": Tc})
        if len(top) >= 25:
            break
    res = {"n_profiles_with_num_pos": len(best), "max_rho": best[0][0] if best else None,
           "top": top}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    for t in top[:12]:
        print(json.dumps(t, ensure_ascii=False))
    print("max_rho", res["max_rho"], "count", res["n_profiles_with_num_pos"])


if __name__ == "__main__":
    main()
