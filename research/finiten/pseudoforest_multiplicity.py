# -*- coding: utf-8 -*-
"""伪森林最小删除集的多重性（R65：c=3 无凝聚的直接检验）。

动机（R62/R64 瓶颈）：F3 插值严格化的关键是 c=3 处"无凝聚"（零温 1RSB 缺席）。
R54–56 仅在 n≤14 观察到"FVS 唯一"（小 n 现象，R56 已警示强有限尺寸效应）。
本脚本把该检验推广到 n=20–60：精确枚举最小伪森林删除集（E0 解）的个数 M：
  - M=1（唯一）：基态"冻结"（零熵），无凝聚的强证据；
  - M=O(poly)：少数解，仍无正复杂度；
  - M 爆炸（≥cap）：解呈指数多，需区分"单簇正熵"与"多簇凝聚"。

方法：ILP（R61-B 的功能定向局部约束）求最优 E0，固定 Σd_v=E0 后逐次
"blocking 约束"枚举互异删除集（d-向量，汉明距离≥1），上限 cap。
"""
import json
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, vstack as sp_vstack

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges
from decycling.paths import out

__all__ = ["build_milp", "optimal_deletion_set", "count_optimal",
           "scan", "run"]


def build_milp(n, edges):
    """构造伪森林去环 ILP（R61-B 局部约束），返回 (A, lb, ub, nvar)。"""
    edges = [tuple(sorted(e)) for e in edges]
    edges = list(dict.fromkeys(edges))
    m = len(edges)
    nvar = n + 2 * m

    def xidx(u, v, ei):
        a, b = edges[ei]
        return n + 2 * ei if (u == a and v == b) else n + 2 * ei + 1

    neigh = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        neigh[u].append((ei, v))
        neigh[v].append((ei, u))

    const_rows, const_lb, const_ub = [], [], []
    for u in range(n):  # (O) 出度 ≤1
        if neigh[u]:
            const_rows.append([(xidx(u, v, ei), 1.0) for ei, v in neigh[u]])
            const_lb.append(-np.inf)
            const_ub.append(1.0)
    for ei, (u, v) in enumerate(edges):  # (A) 反双定向
        const_rows.append([(xidx(u, v, ei), 1.0), (xidx(v, u, ei), 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
    for ei, (u, v) in enumerate(edges):  # (C) 覆盖
        const_rows.append([(xidx(u, v, ei), -1.0), (xidx(v, u, ei), -1.0),
                           (u, -1.0), (v, -1.0)])
        const_lb.append(-np.inf)
        const_ub.append(-1.0)
    for ei, (u, v) in enumerate(edges):  # (N) 删点不定向
        const_rows.append([(xidx(u, v, ei), 1.0), (u, 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
        const_rows.append([(xidx(v, u, ei), 1.0), (v, 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)

    nc = len(const_rows)
    rr, cc, vv = [], [], []
    for ri, row in enumerate(const_rows):
        for (col, val) in row:
            rr.append(ri)
            cc.append(col)
            vv.append(val)
    A = coo_matrix((vv, (rr, cc)), shape=(nc, nvar)).tocsr()
    return A, np.array(const_lb), np.array(const_ub), nvar


def _milp(A, lb, ub, nvar, extra_specs, n):
    """解 min Σd_v，extra_specs = [(coeff_list, rhs)] 为追加 <= 约束。"""
    k = len(extra_specs)
    if k:
        rr, cc, vv = [], [], []
        rhs = np.zeros(k)
        for ri, (coeffs, r) in enumerate(extra_specs):
            rhs[ri] = r
            for (col, val) in coeffs:
                rr.append(ri)
                cc.append(col)
                vv.append(val)
        extra = coo_matrix((vv, (rr, cc)), shape=(k, nvar)).tocsr()
        A2 = sp_vstack([A, extra]).tocsr()
        lb2 = np.concatenate([lb, np.full(k, -np.inf)])
        ub2 = np.concatenate([ub, rhs])
    else:
        A2, lb2, ub2 = A, lb, ub
    c = np.zeros(nvar)
    c[:n] = 1.0
    constraints = LinearConstraint(A2, lb2, ub2)
    return milp(c, integrality=np.ones(nvar), bounds=Bounds(0, 1),
                constraints=constraints, options={"time_limit": 120.0})


def optimal_deletion_set(n, edges):
    """返回 (E0, d_vector)（一个最优删除集）。"""
    A, lb, ub, nvar = build_milp(n, edges)
    res = _milp(A, lb, ub, nvar, [], n)
    if not res.success:
        raise RuntimeError(f"milp failed: {res.message}")
    return int(round(res.fun)), np.round(res.x[:n]).astype(int)


def count_optimal(n, edges, cap=100):
    """枚举互异最优删除集个数（≤cap）。返回 (E0, count, capped)。"""
    A, lb, ub, nvar = build_milp(n, edges)
    E0, d0 = optimal_deletion_set(n, edges)
    # 固定 Σd_v = E0：Σd <= E0 与 -Σd <= -E0
    extra_specs = [
        ([(i, 1.0) for i in range(n)], E0),
        ([(i, -1.0) for i in range(n)], -E0),
    ]
    count = 0
    capped = False
    while count < cap:
        res = _milp(A, lb, ub, nvar, extra_specs, n)
        if not res.success:
            break
        d = np.round(res.x[:n]).astype(int)
        if int(d.sum()) != E0:
            break
        count += 1
        # blocking：Σ_{d=1} d_v - Σ_{d=0} d_v <= num_ones - 1（汉明距离≥1）
        num_ones = int(d.sum())
        extra_specs.append(([(i, 1.0) if d[i] == 1 else (i, -1.0)
                             for i in range(n)], num_ones - 1))
    if count >= cap:
        capped = True
    return E0, count, capped


def scan(ns=(20, 30, 40, 50), c=3.0, seeds=3, cap=100, seed0=0, verbose=True):
    rows = []
    for n in ns:
        for s in range(seeds):
            rng = np.random.default_rng(seed0 + int(c * 1000) + n * 100 + s)
            u, v = sample_er_edges(n, c, rng)
            edges = list(zip(u.tolist(), v.tolist()))
            E0, cnt, capped = count_optimal(n, edges, cap=cap)
            rows.append(dict(n=n, seed=s, E0=E0, multiplicity=cnt,
                             capped=bool(capped)))
            if verbose:
                print(f"n={n:3d} seed={s} E0={E0:2d} multiplicity="
                      f"{cnt}{' (>=cap)' if capped else ''}", flush=True)
    return rows


def run(ns=(20, 30, 40, 50), c=3.0, seeds=3, cap=100, seed0=0, verbose=True):
    rows = scan(ns=ns, c=c, seeds=seeds, cap=cap, seed0=seed0, verbose=verbose)
    path = out("finiten", "pseudoforest_multiplicity.json")
    with open(path, "w") as f:
        json.dump(dict(c=c, ns=list(ns), seeds=seeds, cap=cap, rows=rows),
                  f, indent=1)
    if verbose:
        print(f"落盘 {path}")
    return rows, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", default=[20, 30, 40, 50])
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--cap", type=int, default=100)
    args = ap.parse_args()
    run(ns=args.n, c=args.c, seeds=args.seeds, cap=args.cap, verbose=True)
