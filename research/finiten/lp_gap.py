# -*- coding: utf-8 -*-
"""R196 · LP 松弛积分性间隙标度：裁决"LP 渐近紧 ⟹ gap=o(n)"路线。

功能定向 ILP 的 LP 松弛（连续变量，同 R61-B 约束 O/A/C/N）：
  min Σ d_v  s.t. 出度≤1、反双定向、覆盖、删点不定向（0≤x,d≤1）。
LP ≤ θ_Bethe ≤ E0（R132），故 gap = E0−θ_Bethe ≤ E0−LP = 积分性间隙。
若 E0−LP 在有界度+无桥图上也是 o(n)（非 Θ(n)）⟹ 上界可经 LP 渐近紧闭合
（LP 是纯线性对象，比 min-sum 树结构更易严格分析）。

裁决：ER 2-核（有界度+无桥）/ 链 theta（桥）/ K_n（稠密）/ 网格 的 E0−LP 标度。
"""
import json
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges
from decycling.paths import out
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

OUT = out("finiten", "lp_gap.json")


def lp_pseudoforest(n, edges):
    """LP 松弛（连续）。返回最优值 LP。"""
    edges = [tuple(sorted(e)) for e in edges]
    edges = list(dict.fromkeys(edges))
    m = len(edges)
    if m == 0:
        return 0.0
    neigh = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        neigh[u].append((ei, v))
        neigh[v].append((ei, u))
    nvar = n + 2 * m

    def xidx(u, v, ei):
        a, b = edges[ei]
        return n + 2 * ei if (u == a and v == b) else n + 2 * ei + 1

    rows, cols, vals = [], [], []
    lb, ub = [], []
    # (O) 出度 ≤1
    for u in range(n):
        if neigh[u]:
            for ei, v in neigh[u]:
                rows.append(len(lb)); cols.append(xidx(u, v, ei)); vals.append(1.0)
            lb.append(-np.inf); ub.append(1.0)
    # (A) 反双定向
    for ei, (u, v) in enumerate(edges):
        rows += [len(lb)] * 2; cols += [xidx(u, v, ei), xidx(v, u, ei)]
        vals += [1.0, 1.0]; lb.append(-np.inf); ub.append(1.0)
    # (C) 覆盖  −x_uv − x_vu − d_u − d_v ≤ −1
    for ei, (u, v) in enumerate(edges):
        rows += [len(lb)] * 4
        cols += [xidx(u, v, ei), xidx(v, u, ei), u, v]
        vals += [-1.0, -1.0, -1.0, -1.0]; lb.append(-np.inf); ub.append(-1.0)
    # (N) 删点不定向 x+d≤1
    for ei, (u, v) in enumerate(edges):
        for (a, b) in ((u, v), (v, u)):
            rows += [len(lb)] * 2; cols += [xidx(a, b, ei), a]
            vals += [1.0, 1.0]; lb.append(-np.inf); ub.append(1.0)

    A = coo_matrix((vals, (rows, cols)), shape=(len(lb), nvar)).tocsr()
    c = np.zeros(nvar); c[:n] = 1.0
    res = linprog(c, A_ub=A, b_ub=np.array(ub), bounds=(0, 1), method="highs")
    if not res.success:
        raise RuntimeError(f"linprog failed: {res.message}")
    return float(res.fun)


def theta_adj(L):
    n = 2 + 3 * (L - 1)
    adj = [[] for _ in range(n)]
    def add(u, v):
        adj[u].append(v); adj[v].append(u)
    for p in range(3):
        prev = 0
        for t in range(L):
            cur = 1 if t == L - 1 else 2 + p * (L - 1) + t
            add(prev, cur); prev = cur
    return adj


def chain_adj(k):
    n = 5 * k
    adj = [[] for _ in range(n)]
    def add(u, v):
        adj[u].append(v); adj[v].append(u)
    for i in range(k):
        b = 5 * i
        for leaf in (2, 3, 4):
            add(b, b + leaf); add(b + 1, b + leaf)
        if i < k - 1:
            add(b + 1, 5 * (i + 1))
    return adj


def kn_adj(n):
    return [[j for j in range(n) if j != i] for i in range(n)]


def grid_adj(a, b):
    n = a * b
    adj = [[] for _ in range(n)]
    def add(u, v):
        adj[u].append(v); adj[v].append(u)
    for i in range(a):
        for j in range(b):
            v = i * b + j
            if i + 1 < a:
                add(v, (i + 1) * b + j)
            if j + 1 < b:
                add(v, i * b + j + 1)
    return adj


def gap_row(adj):
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    E0 = optimal_deletion_set(n, edges)[0]
    LP = lp_pseudoforest(n, edges)
    return int(E0), round(LP, 6), round(E0 - LP, 6)


def main():
    rows = {}
    # ER 2-核（有界度+无桥）
    c = 3.0
    er = {}
    for n, seeds in ((12, 6), (16, 5), (20, 5), (24, 4), (28, 4)):
        vals = []
        for s in range(seeds):
            rng = np.random.default_rng(7000 + n * 10 + s)
            u, v = sample_er_edges(n, c, rng)
            adj = [[] for _ in range(n)]
            for a, b in zip(u.tolist(), v.tolist()):
                adj[a].append(b); adj[b].append(a)
            E0, LP, g = gap_row(adj)
            vals.append((E0, LP, g))
        er[n] = dict(E0_mean=float(np.mean([x[0] for x in vals])),
                     LP_mean=float(np.mean([x[1] for x in vals])),
                     ig_mean=float(np.mean([x[2] for x in vals])),
                     ig_n=float(np.mean([x[2] / n for x in vals])))
        print(f"ER n={n:3d} E0={er[n]['E0_mean']:.2f} LP={er[n]['LP_mean']:.2f} "
              f"间隙={er[n]['ig_mean']:.3f} 间隙/n={er[n]['ig_n']:.4f}", flush=True)
    rows["ER"] = er

    # theta / 链 / K_n / 网格
    for name, adj in (("theta_L30", theta_adj(30)),
                      ("chain_k8", chain_adj(8)),
                      ("K8", kn_adj(8)),
                      ("K10", kn_adj(10)),
                      ("grid4x5", grid_adj(4, 5)),
                      ("grid5x5", grid_adj(5, 5))):
        E0, LP, g = gap_row(adj)
        rows[name] = dict(n=len(adj), E0=E0, LP=LP, ig=g,
                          ig_n=round(g / len(adj), 6))
        print(f"{name:12s} n={len(adj):3d} E0={E0} LP={LP:.3f} 间隙={g:.3f} "
              f"间隙/n={g/len(adj):.4f}", flush=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
