# -*- coding: utf-8 -*-
"""
R2437-A：可实现剖面锥的普查 —— 判定 K 的最小型式能否被"线性/凸"证书承担

对象：$H$ 为有限简单图、$u,v,w$ 互异；$Z_\pi(t=1)$ 为五类森林计数
  z=(Z_1, Z_uv, Z_vw, Z_uw, Z_5),  T_c=(a+c)(b+c)-n(e-c)   [a=Z_uv,b=Z_vw,c=Z_uw,e=Z_5,n=Z_1]
问：
 (Q1) 所有可实现 z 是否 T_c>=0；
 (Q2) 归一化 z/Z 的凸包上 min T_c 是否仍 >=0（即凸证书是否可能）；
 (Q3) 紧面（T_c=0）出现在哪些可实现点上；凸包的极端射线是什么。
输出 decycling_results/finiten/r2437_profile_cone.json
"""
import itertools
import json
import os
import random

import numpy as np

OUT = os.path.join("decycling_results", "finiten", "r2437_profile_cone.json")


def forests_of(n, edges):
    """用回滚式并查集枚举全部森林（返回每个森林的分量标号元组）"""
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
        # 不含第 i 条边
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


def profile_for_triple(part_hist, n, u, v, w):
    z = [0, 0, 0, 0, 0]
    for part, cnt in part_hist.items():
        cu, cv, cw = part[u], part[v], part[w]
        if cu == cw == cv:
            z[4] += cnt
        elif cu == cv:
            z[1] += cnt
        elif cv == cw:
            z[2] += cnt
        elif cu == cw:
            z[3] += cnt
        else:
            z[0] += cnt
    return z


def Tc(z):
    n, a, b, c, e = z
    return (a + c) * (b + c) - n * (e - c)


def collect(n, graphs, triples_per_graph=None, tag=""):
    pts = []
    for ei, edges in enumerate(graphs):
        fl = forests_of(n, edges)
        hist = {}
        for part in fl:
            hist[part] = hist.get(part, 0) + 1
        trips = list(itertools.permutations(range(n), 3))
        if triples_per_graph is not None:
            trips = trips[:triples_per_graph]
        for (u, v, w) in trips:
            z = profile_for_triple(hist, n, u, v, w)
            pts.append(tuple(z))
    return pts


def main():
    rng = random.Random(20261127)
    pts = []
    # n=3,4,5 全部图
    for n in (3, 4, 5):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            pts += collect(n, [edges])
    # n=6 随机
    n = 6
    pairs = list(itertools.combinations(range(n), 2))
    for _ in range(260):
        m = rng.randint(5, 15)
        es = rng.sample(pairs, m)
        pts += collect(n, [es])
    # n=7 稀疏随机
    n = 7
    pairs = list(itertools.combinations(range(n), 2))
    for _ in range(40):
        m = rng.randint(6, 11)
        es = rng.sample(pairs, m)
        pts += collect(n, [es])

    pts = [p for p in pts if sum(p) > 0]
    arr = np.array(pts, dtype=np.int64)
    q = np.array([Tc(p) for p in pts], dtype=np.int64)
    res = {
        "n_points": len(pts),
        "min_Tc": int(q.min()),
        "n_negative": int((q < 0).sum()),
        "n_zero": int((q == 0).sum()),
        "zero_profiles_unique": sorted(set(tuple(p) for p, qq in zip(pts, q) if qq == 0))[:40],
    }
    # 归一化 + 凸包
    Zs = arr.sum(axis=1)
    norm = arr / Zs[:, None]
    # 投影到 (a,b,c,e)
    P = norm[:, 1:5]
    from scipy.spatial import ConvexHull
    try:
        h = ConvexHull(P)
        V = P[h.vertices]
        # 顶点上的 Q
        qv = []
        for vv in V:
            z = np.array([1 - vv.sum(), vv[0], vv[1], vv[2], vv[3]])
            qv.append(Tc(z))
        qv = np.array(qv)
        res["hull_vertices"] = int(len(V))
        res["min_Tc_on_vertices"] = float(qv.min())
        # 随机凸组合
        rng2 = np.random.default_rng(7)
        lam = rng2.dirichlet(np.ones(len(V)), size=200000)
        X = lam @ V
        QX = np.array([Tc(np.array([1 - x.sum(), x[0], x[1], x[2], x[3]])) for x in X])
        res["min_Tc_in_hull_random"] = float(QX.min())
        res["frac_negative_in_hull"] = float((QX < -1e-12).mean())
        # 极端顶点（按 Z_c 或 T_c 附近）
        res["hull_vertex_sample"] = [[round(float(t), 5) for t in vv] for vv in V[:25]]
        res["hull_vertex_Q"] = [round(float(t), 6) for t in qv[:25]]
        # 面的法向（最近零面）
        res["n_facets"] = int(len(h.equations))
        res["facet_equations_sample"] = [[round(float(t), 5) for t in eq]
                                          for eq in h.equations[:15]]
    except Exception as ex:
        res["hull_error"] = str(ex)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items()
                      if k not in ("zero_profiles_unique", "hull_vertex_sample",
                                   "hull_vertex_Q", "facet_equations_sample")},
                     ensure_ascii=False))
    print("zeros:", res["zero_profiles_unique"][:12])
    print("saved", OUT)


if __name__ == "__main__":
    main()
