# -*- coding: utf-8 -*-
"""R2437-A 补：提取凸包内 Q<0 的显式见证（线性证书 no-go 的定量载体）"""
import itertools
import json
import os
import random

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import ConvexHull

OUT = os.path.join("decycling_results", "finiten", "r2437_profile_cone.json")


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


def Tc(z):
    n, a, b, c, e = z
    return (a + c) * (b + c) - n * (e - c)


def main():
    rng = random.Random(20261127)
    pts = []
    for n in (3, 4, 5):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            fl = forests_of(n, edges)
            hist = {}
            for part in fl:
                hist[part] = hist.get(part, 0) + 1
            for (u, v, w) in itertools.permutations(range(n), 3):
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
                pts.append(tuple(z))
    pts = [p for p in pts if sum(p) > 0]
    arr = np.array(pts, dtype=np.int64)
    norm = arr / arr.sum(axis=1)[:, None]
    P = norm[:, 1:5]
    h = ConvexHull(P)
    V = P[h.vertices]
    A, b = h.equations[:, :4], -h.equations[:, 4]

    def f(x):
        z = np.array([1 - x.sum(), x[0], x[1], x[2], x[3]])
        n, a, bb, c, e = z
        return (a + c) * (bb + c) - n * (e - c)

    best = None
    rng2 = np.random.default_rng(11)
    for _ in range(400):
        lam = rng2.dirichlet(np.ones(len(V)))
        x0 = lam @ V
        if np.any(A @ x0 - b > 1e-9):
            continue
        r = minimize(f, x0, method='SLSQP',
                     constraints=[{'type': 'ineq', 'fun': lambda x: b - A @ x}],
                     options={'ftol': 1e-14, 'maxiter': 300})
        if r.success and (best is None or r.fun < best.fun):
            best = r
    res = {}
    if best is not None:
        x = best.x
        z = np.array([1 - x.sum(), x[0], x[1], x[2], x[3]])
        res = {
            "min_Tc_hull": float(best.fun),
            "argmin_normalized_(n,a,b,c,e)": [round(float(t), 6) for t in z],
            "argmin_Tc": float(Tc(z)),
            "feasibility_residual": float(np.max(A @ x - b)),
        }
        # 用整数剖面近似（取 Z=100 后取整）
        zi = np.round(z * 100).astype(int)
        res["nearby_integer_profile"] = [int(t) for t in zi]
        res["Tc_at_nearby_integer"] = int(Tc(zi))
    # 统计：Z=1 切片上的负区比例（随机凸组合）
    lam = rng2.dirichlet(np.ones(len(V)), size=400000)
    X = lam @ V
    QX = np.array([f(x) for x in X])
    res["random_hull_min"] = float(QX.min())
    res["random_hull_neg_frac"] = float((QX < -1e-9).mean())
    old = json.load(open(OUT, encoding="utf-8")) if os.path.exists(OUT) else {}
    old.update(res)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(old, fh, ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False))


if __name__ == "__main__":
    main()
