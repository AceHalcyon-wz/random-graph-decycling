# -*- coding: utf-8 -*-
"""森林 FVS（反馈顶点集）最小删除集的多重性（R66：区分"森林唯一"与"伪森林少解"）。

R65 发现伪森林最小删除集是"少解/子指数"（n=20–40 多重性 1~100）。R54–56 的
"FVS 唯一"是 FOREST 侧、n≤14 的有限尺寸观察。本脚本把 FOREST FVS 的多重性
精确枚举到 n=20–40，用 MTZ 无环 ILP（功能定向 + 势函数拓扑序），检验：
  - 森林 FVS 在 n≥20 是否仍"唯一"（M=1）？
  - 与伪森林"少解"（R65）的分界线在哪？

MTZ 无环：功能定向（出度≤1）+ 覆盖（同 R61-B）+ 势函数 p_u < p_v 对每条定向边
（拓扑序 ⟹ 无有向环 ⟹ 森林）。势 p 连续、d/x 二值 → MIP（scipy milp/HiGHS）。
"""
import json
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, vstack as sp_vstack

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges
from decycling.paths import out

__all__ = ["build_forest_milp", "forest_fvs", "forest_fvs_multiplicity",
           "scan", "run"]


def build_forest_milp(n, edges, Mbig=None):
    """构造森林 FVS ILP。返回 (A, lb, ub, nvar, n, d_slice, p_slice)。

    变量序：d[0..n-1], x[有向边 2m], p[0..n-1]（势，连续）。
    """
    edges = [tuple(sorted(e)) for e in edges]
    edges = list(dict.fromkeys(edges))
    m = len(edges)
    if Mbig is None:
        Mbig = n
    nvar = n + 2 * m + n  # d + x + p

    def xidx(u, v, ei):
        a, b = edges[ei]
        return n + 2 * ei if (u == a and v == b) else n + 2 * ei + 1

    def pidx(u):
        return n + 2 * m + u

    neigh = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        neigh[u].append((ei, v))
        neigh[v].append((ei, u))

    const_rows, const_lb, const_ub = [], [], []
    # (O) 出度 ≤1
    for u in range(n):
        if neigh[u]:
            const_rows.append([(xidx(u, v, ei), 1.0) for ei, v in neigh[u]])
            const_lb.append(-np.inf)
            const_ub.append(1.0)
    # (A) 反双定向
    for ei, (u, v) in enumerate(edges):
        const_rows.append([(xidx(u, v, ei), 1.0), (xidx(v, u, ei), 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
    # (C) 覆盖：x_uv + x_vu + d_u + d_v >= 1
    for ei, (u, v) in enumerate(edges):
        const_rows.append([(xidx(u, v, ei), -1.0), (xidx(v, u, ei), -1.0),
                           (u, -1.0), (v, -1.0)])
        const_lb.append(-np.inf)
        const_ub.append(-1.0)
    # (N) 删点不定向：x_uv + d_u <= 1
    for ei, (u, v) in enumerate(edges):
        const_rows.append([(xidx(u, v, ei), 1.0), (u, 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
        const_rows.append([(xidx(v, u, ei), 1.0), (v, 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
    # (ACYCLE) MTZ：p_u - p_v + M*x_uv <= M - 1  （x_uv=1 ⟹ p_u < p_v）
    for ei, (u, v) in enumerate(edges):
        const_rows.append([(pidx(u), 1.0), (pidx(v), -1.0),
                           (xidx(u, v, ei), Mbig)])
        const_lb.append(-np.inf)
        const_ub.append(Mbig - 1)
        const_rows.append([(pidx(v), 1.0), (pidx(u), -1.0),
                           (xidx(v, u, ei), Mbig)])
        const_lb.append(-np.inf)
        const_ub.append(Mbig - 1)

    nc = len(const_rows)
    rr, cc, vv = [], [], []
    for ri, row in enumerate(const_rows):
        for (col, val) in row:
            rr.append(ri)
            cc.append(col)
            vv.append(val)
    A = coo_matrix((vv, (rr, cc)), shape=(nc, nvar)).tocsr()
    return A, np.array(const_lb), np.array(const_ub), nvar, n


def forest_fvs(n, edges):
    """返回 (φ, d_vector)（森林 FVS 最优删除集）。"""
    Mbig = n
    A, lb, ub, nvar, _ = build_forest_milp(n, edges, Mbig)
    m = (nvar - 2 * n) // 2
    c = np.zeros(nvar)
    c[:n] = 1.0
    integrality = np.ones(nvar)
    integrality[n + 2 * m:] = 0  # p 连续
    bounds = Bounds(np.zeros(nvar), np.full(nvar, np.inf))
    # 收紧 p 上界到 Mbig
    ub_all = np.ones(nvar)
    ub_all[n + 2 * m:] = Mbig
    bounds = Bounds(np.zeros(nvar), ub_all)
    constraints = LinearConstraint(A, lb, ub)
    res = milp(c, integrality=integrality, bounds=bounds,
               constraints=constraints, options={"time_limit": 120.0})
    if not res.success:
        raise RuntimeError(f"milp failed: {res.message}")
    return int(round(res.fun)), np.round(res.x[:n]).astype(int)


def forest_fvs_multiplicity(n, edges, cap=100):
    """枚举互异最优森林 FVS 个数（≤cap）。"""
    Mbig = n
    A, lb, ub, nvar, _ = build_forest_milp(n, edges, Mbig)
    m = (nvar - 2 * n) // 2
    phi, d0 = forest_fvs(n, edges)
    extra_specs = [
        ([(i, 1.0) for i in range(n)], phi),
        ([(i, -1.0) for i in range(n)], -phi),
    ]
    c = np.zeros(nvar)
    c[:n] = 1.0
    integrality = np.ones(nvar)
    integrality[n + 2 * m:] = 0
    ub_all = np.ones(nvar)
    ub_all[n + 2 * m:] = Mbig
    bounds = Bounds(np.zeros(nvar), ub_all)

    def solve(extra_specs):
        k = len(extra_specs)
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
        constraints = LinearConstraint(A2, lb2, ub2)
        return milp(c, integrality=integrality, bounds=bounds,
                    constraints=constraints, options={"time_limit": 120.0})

    count = 0
    capped = False
    while count < cap:
        res = solve(extra_specs)
        if not res.success:
            break
        d = np.round(res.x[:n]).astype(int)
        if int(d.sum()) != phi:
            break
        count += 1
        num_ones = int(d.sum())
        extra_specs.append(([(i, 1.0) if d[i] == 1 else (i, -1.0)
                             for i in range(n)], num_ones - 1))
    if count >= cap:
        capped = True
    return phi, count, capped


def scan(ns=(20, 30, 40), c=3.0, seeds=3, cap=100, seed0=0, verbose=True):
    rows = []
    for n in ns:
        for s in range(seeds):
            rng = np.random.default_rng(seed0 + int(c * 1000) + n * 100 + s)
            u, v = sample_er_edges(n, c, rng)
            edges = list(zip(u.tolist(), v.tolist()))
            phi, cnt, capped = forest_fvs_multiplicity(n, edges, cap=cap)
            rows.append(dict(n=n, seed=s, phi=phi, multiplicity=cnt,
                             capped=bool(capped)))
            if verbose:
                print(f"n={n:3d} seed={s} phi={phi:2d} multiplicity="
                      f"{cnt}{' (>=cap)' if capped else ''}", flush=True)
    return rows


def run(ns=(20, 30, 40), c=3.0, seeds=3, cap=100, seed0=0, verbose=True):
    rows = scan(ns=ns, c=c, seeds=seeds, cap=cap, seed0=seed0, verbose=verbose)
    path = out("finiten", "forest_fvs_multiplicity.json")
    with open(path, "w") as f:
        json.dump(dict(c=c, ns=list(ns), seeds=seeds, cap=cap, rows=rows),
                  f, indent=1)
    if verbose:
        print(f"落盘 {path}")
    return rows, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", default=[20, 30, 40])
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--cap", type=int, default=100)
    args = ap.parse_args()
    run(ns=args.n, c=args.c, seeds=args.seeds, cap=args.cap, verbose=True)
