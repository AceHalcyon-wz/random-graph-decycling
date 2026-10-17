# -*- coding: utf-8 -*-
"""伪森林去环数 E0(G) 的精确 ILP 计算（F3 伪森林插值主线的决定性实验）。

## 背景（R59 重开 F3）
伪森林 ⟺ 存在每点出度 ≤1 的定向（functional orientation，局部约束）。
G[V'] 是伪森林 ⟺ G[V'] 可定向使每点出度 ≤1 ⟺ 每连通分量 |E| ≤ |V|（单环/树）。

伪森林去环数 E0(G) := min{|S| : G−S 为伪森林} = n − max{|V'| : G[V'] 伪森林}。
定理 E：0 ≤ φ(G) − E0(G) = o(n)（伪森林渐近免费），故 lim E0/n = lim φ/n。
本脚本精确计算有限 n 的 E0(G)/n，与空腔值 θ_RS 对照：
  - 若 E0/n ↓ θ_RS（c=3: 0.13480）⟹ F3 前提成立（伪森林去环密度的 RS 值可达且精确）；
  - 若 E0/n → 他值 ⟹ F3 前提被证伪。

## ILP 建模（min |S| s.t. G[V−S] 出度≤1 可定向）
变量：d_v ∈ {0,1}（删除指示）；x_{(u,v)} ∈ {0,1}（定向 u→v，仅对每条无向边两个方向）。
约束（全部 ≤ 形式）：
  (O)  出度 ≤1：Σ_{v∈N(u)} x_{(u,v)} ≤ 1                     ∀u
  (A)  反双定向：x_{(u,v)} + x_{(v,u)} ≤ 1                   ∀边 (u,v)
  (C)  覆盖：−x_{(u,v)} − x_{(v,u)} − d_u − d_v ≤ −1          ∀边 (u,v)
       （两端皆留 ⟹ 该边恰被一端定向一次）
  (N)  删点不定向：x_{(u,v)} + d_u ≤ 1                        ∀有向边 u→v
目标：min Σ_v d_v。

正确性：定向 ⟺ 伪森林的等价性（|E(分量)| ≤ |V(分量)| 充要）+ 覆盖约束恰把
G[V−S] 的每条边定向一次 ⟹ ILP 最优值 = E0(G) 精确。

## 验证路径（独立于 ILP）
  V1  命名小图（K4/三角形/蝴蝶结/theta=K_{2,3}/C4/树）人工期望值；
  V2  n ≤ 18 随机图暴力枚举所有子集 ↔ ILP（并查集独立判伪森林）。
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges
from decycling.paths import out

__all__ = ["is_pseudoforest", "ilp_pseudoforest_decycling",
           "brute_pseudoforest_decycling", "selftest", "scan", "run"]


# ---------------------------------------------------------------------------
# 独立判伪森林（并查集：每分量 |E| ≤ |V|）
# ---------------------------------------------------------------------------
def is_pseudoforest(n, edges, keep=None):
    """keep[i]=True 表示顶点 i 在诱导子图中。返回该诱导子图是否为伪森林。"""
    keep = np.ones(n, dtype=bool) if keep is None else np.asarray(keep, dtype=bool)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    # 只保留两端点都 keep 的边
    for u, v in edges:
        if keep[u] and keep[v]:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
    # 每分量计数顶点与边
    vcnt = {}
    for i in range(n):
        if keep[i]:
            r = find(i)
            vcnt[r] = vcnt.get(r, 0) + 1
    ecnt = {}
    for u, v in edges:
        if keep[u] and keep[v]:
            r = find(u)
            ecnt[r] = ecnt.get(r, 0) + 1
    return all(ecnt.get(r, 0) <= vcnt[r] for r in vcnt)


# ---------------------------------------------------------------------------
# 精确 ILP
# ---------------------------------------------------------------------------
def ilp_pseudoforest_decycling(n, edges):
    """返回 E0(G) = min |S| : G−S 为伪森林（精确）。"""
    edges = [tuple(sorted(e)) for e in edges]
    edges = list(dict.fromkeys(edges))  # 去重（简单图保险）
    m = len(edges)
    if m == 0:
        return 0
    # 邻接表：neigh[u] = list of (edge_idx, v)
    neigh = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        neigh[u].append((ei, v))
        neigh[v].append((ei, u))
    # 变量序：d[0..n-1]，然后每个有向边 u->v 一个 x
    nvar = n + 2 * m

    def xidx(u, v, ei):
        # 有向边 u->v 的 x 变量下标：若 edges[ei]==(u,v) 则 n+2ei，否则 n+2ei+1
        a, b = edges[ei]
        if u == a and v == b:
            return n + 2 * ei
        return n + 2 * ei + 1

    rows, cols, vals = [], [], []
    lb, ub = [], []

    # 直接用列表收集，最后统一建稀疏矩阵
    const_rows = []
    const_lb = []
    const_ub = []
    # (O) 出度 ≤1
    for u in range(n):
        if not neigh[u]:
            continue
        row = [(xidx(u, v, ei), 1.0) for ei, v in neigh[u]]
        const_rows.append(row)
        const_lb.append(-np.inf)
        const_ub.append(1.0)
    # (A) 反双定向
    for ei, (u, v) in enumerate(edges):
        const_rows.append([(xidx(u, v, ei), 1.0), (xidx(v, u, ei), 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
    # (C) 覆盖（两端皆留 ⟹ 恰一次定向）⟹  −x_uv − x_vu − d_u − d_v ≤ −1
    for ei, (u, v) in enumerate(edges):
        const_rows.append([(xidx(u, v, ei), -1.0), (xidx(v, u, ei), -1.0),
                           (u, -1.0), (v, -1.0)])
        const_lb.append(-np.inf)
        const_ub.append(-1.0)
    # (N) 删点不定向  x_{u->v} + d_u ≤ 1
    for ei, (u, v) in enumerate(edges):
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

    c = np.zeros(nvar)
    c[:n] = 1.0
    integrality = np.ones(nvar)
    constraints = LinearConstraint(A, np.array(const_lb), np.array(const_ub))
    res = milp(c, integrality=integrality, bounds=Bounds(0, 1),
               constraints=constraints, options={"time_limit": 120.0})
    if not res.success:
        raise RuntimeError(f"milp failed: {res.message}")
    return int(round(res.fun))


# ---------------------------------------------------------------------------
# 暴力枚举（独立验证）
# ---------------------------------------------------------------------------
def brute_pseudoforest_decycling(n, edges):
    """n ≤ 20 的子集枚举，返回精确 E0(G)。"""
    best = n
    for mask in range(1 << n):
        keep = np.zeros(n, dtype=bool)
        for i in range(n):
            keep[i] = bool(mask & (1 << i))
        ndel = int((~keep).sum())
        if ndel >= best:
            continue
        if is_pseudoforest(n, edges, keep):
            best = ndel
    return best


# ---------------------------------------------------------------------------
# 自检
# ---------------------------------------------------------------------------
def selftest(verbose=True):
    """V1 命名小图 + V2 随机图暴力枚举 ↔ ILP。"""
    def E(n, edges):
        return sorted((tuple(sorted(e)) for e in edges))

    cases = [
        # (n, edges, expected_E0, name)
        (3, [(0, 1), (1, 2), (0, 2)], 0, "三角形(已伪森林)"),
        (4, [(0, 1), (1, 2), (2, 3), (3, 0)], 0, "C4(单环)"),
        (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 1, "K4"),
        (5, [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (2, 4)], 1, "蝴蝶结(两三角共点)"),
        (5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)], 1, "theta K_{2,3}"),
        (5, [(0, 1), (1, 2), (2, 3), (3, 4)], 0, "树 P5"),
    ]
    ok = True
    if verbose:
        print("== V1: 命名小图 ==")
    for n, edges, exp, name in cases:
        got = ilp_pseudoforest_decycling(n, edges)
        good = got == exp
        ok &= good
        if verbose:
            print(f"  {name:22s} E0={got} (期望 {exp}) {'OK' if good else 'FAIL'}")

    if verbose:
        print("== V2: 随机图暴力枚举 ↔ ILP ==")
    rng = np.random.default_rng(12345)
    for n in (8, 10, 12, 14, 16, 18):
        for t in range(3):
            u, v = sample_er_edges(n, 3.0, rng)
            edges = list(zip(u.tolist(), v.tolist()))
            b = brute_pseudoforest_decycling(n, edges)
            g = ilp_pseudoforest_decycling(n, edges)
            good = b == g
            ok &= good
            if verbose:
                print(f"  n={n:2d} #{t}: brute={b} ILP={g} "
                      f"{'OK' if good else 'FAIL'}")
    if verbose:
        print("SELFTEST", "PASSED" if ok else "FAILED")
    return ok


# ---------------------------------------------------------------------------
# 有限 n 扫描
# ---------------------------------------------------------------------------
def scan(cs=(3.0,), ns=(30, 40, 50, 60, 80, 100, 125, 150),
         nseed=10, seed0=0, verbose=True):
    rows = []
    for c in cs:
        for n in ns:
            for s in range(nseed):
                rng = np.random.default_rng(seed0 + int(c * 1000) + n * 100 + s)
                u, v = sample_er_edges(n, c, rng)
                edges = list(zip(u.tolist(), v.tolist()))
                t0 = time.time()
                e0 = ilp_pseudoforest_decycling(n, edges)
                rows.append(dict(c=c, n=n, seed=s, E0=e0, rho=e0 / n,
                                 secs=time.time() - t0))
                if verbose:
                    print(f"c={c:.1f} n={n:3d} seed={s:2d} E0={e0:3d} "
                          f"rho={e0 / n:.5f} ({rows[-1]['secs']:.1f}s)",
                          flush=True)
    return rows


def run(cs=(3.0,), ns=(30, 40, 50,60, 80, 100, 125, 150),
        nseed=10, seed0=0, verbose=True):
    ok = selftest(verbose=verbose)
    if not ok:
        raise RuntimeError("SELFTEST FAILED — 拒绝运行扫描")
    rows = scan(cs=cs, ns=ns, nseed=nseed, seed0=seed0, verbose=verbose)
    path = out("finiten", "pseudoforest_decycling.json")
    with open(path, "w") as f:
        json.dump(dict(selftest=ok, cs=list(cs), ns=list(ns), nseed=nseed,
                       rows=rows), f, indent=1)
    if verbose:
        print(f"落盘 {path} ({len(rows)} 实例)")
    return rows, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--c", type=float, nargs="+", default=[3.0])
    ap.add_argument("--n", type=int, nargs="+",
                    default=[30, 40, 50, 60, 80, 100, 125, 150])
    ap.add_argument("--nseed", type=int, default=10)
    args = ap.parse_args()
    if args.selftest:
        selftest(verbose=True)
    else:
        run(cs=args.c, ns=args.n, nseed=args.nseed, verbose=True)
