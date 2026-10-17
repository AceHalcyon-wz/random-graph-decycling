"""R405：定理 E(b) 的有限 n 检验 —— 伪森林松弛代价 φ−E0 与单环分量数 u。

三类对象同时测量（同一批图）：
  E0(G)  = min |S| : G−S 为伪森林          （精确 ILP，成对因子语义）
  phi(G) = min |S| : G−S 为森林             （精确 ILP，MTZ 势函数）
  u(G)   = ILP 最优伪森林解的单环分量数      （⟹ φ ≤ E0 + u 的构造性见证）

另记录：分量数、分量大小剖面、最优伪森林的边数/点数比（检验"全单环刚性填装"）。
R404-A 断言 u = O(n/log n) = o(n)；本脚本给出 n ≤ 200 的直接证据与趋势。
"""
from __future__ import annotations

import os
import sys
import json
import time
from collections import Counter

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402


# ---------------------------------------------------------------------------
# 图采样
# ---------------------------------------------------------------------------
def er_graph(n, c, rng):
    """简单 ER：逐对伯努利（n ≤ 300 足够快）。"""
    p = c / n
    A = rng.random((n, n)) < p
    A = np.triu(A, 1)
    iu, iv = np.nonzero(A)
    return int(n), [(int(a), int(b)) for a, b in zip(iu, iv)]


def regular_graph(n, d, rng):
    """配置模型 + 去重重试 + 简单图修复（小 n 足够）。"""
    for _ in range(400):
        stubs = np.repeat(np.arange(n), d)
        rng.shuffle(stubs)
        e1, e2 = stubs[0::2], stubs[1::2]
        lo = np.minimum(e1, e2)
        hi = np.maximum(e1, e2)
        ok = lo != hi
        key = lo[ok] * n + hi[ok]
        uniq = np.unique(key)
        if len(uniq) == len(key):
            return int(n), [(int(k // n), int(k % n)) for k in uniq]
    raise RuntimeError("regular sampling failed")


# ---------------------------------------------------------------------------
# E0：伪森林去环（成对因子 ILP），可选返回解
# ---------------------------------------------------------------------------
def ilp_pf_decycling(n, edges, with_solution=False, time_limit=120.0):
    edges = [tuple(sorted(e)) for e in edges]
    edges = list(dict.fromkeys(edges))
    m = len(edges)
    if m == 0:
        return (0, np.zeros(n, dtype=bool)) if with_solution else 0
    neigh = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        neigh[u].append((ei, v))
        neigh[v].append((ei, u))
    nvar = n + 2 * m

    def xidx(u, v, ei):
        a, b = edges[ei]
        return n + 2 * ei if (u == a and v == b) else n + 2 * ei + 1

    const_rows, const_lb, const_ub = [], [], []
    for u in range(n):                                    # 出度 ≤ 1
        if neigh[u]:
            const_rows.append([(xidx(u, v, ei), 1.0) for ei, v in neigh[u]])
            const_lb.append(-np.inf)
            const_ub.append(1.0)
    for ei, (u, v) in enumerate(edges):                   # 禁止双向
        const_rows.append([(xidx(u, v, ei), 1.0), (xidx(v, u, ei), 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
    for ei, (u, v) in enumerate(edges):                   # 覆盖
        const_rows.append([(xidx(u, v, ei), -1.0), (xidx(v, u, ei), -1.0),
                           (u, -1.0), (v, -1.0)])
        const_lb.append(-np.inf)
        const_ub.append(-1.0)
    for ei, (u, v) in enumerate(edges):                   # 删点不定向
        const_rows.append([(xidx(u, v, ei), 1.0), (u, 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)
        const_rows.append([(xidx(v, u, ei), 1.0), (v, 1.0)])
        const_lb.append(-np.inf)
        const_ub.append(1.0)

    rr, cc, vv = [], [], []
    for ri, row in enumerate(const_rows):
        for col, val in row:
            rr.append(ri)
            cc.append(col)
            vv.append(val)
    A = coo_matrix((vv, (rr, cc)), shape=(len(const_rows), nvar)).tocsr()

    c = np.zeros(nvar)
    c[:n] = 1.0
    res = milp(c, integrality=np.ones(nvar), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, np.array(const_lb),
                                            np.array(const_ub)),
               options={"time_limit": time_limit})
    if not res.success:
        raise RuntimeError(f"pf milp failed: {res.message}")
    val = int(round(res.fun))
    if not with_solution:
        return val
    dele = np.asarray(res.x[:n]) > 0.5
    return val, dele


# ---------------------------------------------------------------------------
# phi：森林 FVS —— 复用既有已验证 MTZ ILP（research/finiten/forest_fvs_multiplicity）
# ---------------------------------------------------------------------------
def ilp_forest_fvs(n, edges, time_limit=180.0):
    from research.finiten.forest_fvs_multiplicity import forest_fvs
    phi, _ = forest_fvs(n, edges)
    return int(phi)


# ---------------------------------------------------------------------------
# 结构量：分量分解
# ---------------------------------------------------------------------------
def components(n, edges):
    par = list(range(n))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru != rv:
            par[ru] = rv
    comp = {}
    for v in range(n):
        comp.setdefault(find(v), []).append(v)
    return list(comp.values())


def induced_structure(n, edges, keep):
    """给定保留集 keep（bool），返回 (分量数, 单环分量数, 点数, 边数, 分量大小剖面)。"""
    idx = {v: i for i, v in enumerate(np.nonzero(keep)[0])}
    sub = [(idx[u], idx[v]) for u, v in edges if u in idx and v in idx]
    k = len(idx)
    comps = components(k, sub)
    ec = Counter()
    for u, v in sub:
        pass
    # 每个分量的边数
    comp_id = {}
    for ci, c in enumerate(comps):
        for v in c:
            comp_id[v] = ci
    ecnt = Counter()
    for u, v in sub:
        ecnt[comp_id[u]] += 1
    unicyclic = sum(1 for ci, c in enumerate(comps)
                    if ecnt[ci] == len(c) and len(c) >= 3)
    trees = sum(1 for ci, c in enumerate(comps) if ecnt[ci] == len(c) - 1)
    isolated = sum(1 for ci, c in enumerate(comps)
                   if len(c) == 1 and ecnt[ci] == 0)
    return dict(ncomp=len(comps), unicyclic=unicyclic, trees=trees,
                isolated=isolated, k=k, edges=len(sub),
                sizes=sorted((len(c) for c in comps), reverse=True)[:8])


# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# 2-核归约（E0(G) = E0(2-core(G))；边际树不影响伪森林去环数）
# ---------------------------------------------------------------------------
def two_core(n, edges):
    deg = np.zeros(n, dtype=int)
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    alive = np.ones(n, dtype=bool)
    changed = True
    while changed:
        changed = False
        for v in np.nonzero(alive)[0]:
            if deg[v] < 2:
                alive[v] = False
                changed = True
        deg[:] = 0
        for u, v in edges:
            if alive[u] and alive[v]:
                deg[u] += 1
                deg[v] += 1
    idx = {int(v): i for i, v in enumerate(np.nonzero(alive)[0])}
    sub = [(idx[int(u)], idx[int(v)]) for u, v in edges
           if alive[u] and alive[v]]
    return len(idx), sub


def run(kind="er", params=(3.0,), ns=(40, 60, 80, 100), seeds=5,
        time_limit=180.0, verbose=True, do_phi=True, tag="pf_relax_gap.json",
        use_core=True):
    rows = []
    for p in params:
        for n in ns:
            for s in range(seeds):
                rng = np.random.default_rng(1000 * hash((kind, p, n)) % 2**31 + s)
                if kind == "er":
                    nn, edges = er_graph(n, p, rng)
                else:
                    nn, edges = regular_graph(n, int(p), rng)
                t0 = time.time()
                nc, sub = two_core(nn, edges) if use_core else (nn, edges)
                try:
                    E0, dele = ilp_pf_decycling(nc, sub, with_solution=True,
                                                time_limit=time_limit)
                    keep = ~dele
                    st = induced_structure(nc, sub, keep)
                except Exception as exc:                      # noqa: BLE001
                    if verbose:
                        print("  E0 fail", kind, p, n, s, exc)
                    continue
                if do_phi:
                    try:
                        phi = ilp_forest_fvs(nc, sub, time_limit=time_limit)
                    except Exception as exc:                  # noqa: BLE001
                        if verbose:
                            print("  phi fail", kind, p, n, s, exc)
                        phi = None
                else:
                    phi = None
                row = dict(kind=kind, param=float(p), n=nn, seed=s,
                           n_core=nc, m_core=len(sub),
                           E0=E0, phi=phi, gap=(None if phi is None
                                                else phi - E0),
                           u=st["unicyclic"], ncomp=st["ncomp"],
                           trees=st["trees"], iso=st["isolated"],
                           k=st["k"], e_sub=st["edges"],
                           top_sizes=st["sizes"], secs=round(time.time() - t0, 1))
                rows.append(row)
                if verbose:
                    print(f"  {kind} p={p} n={nn} s={s}: E0={E0} phi={phi} "
                          f"gap={row['gap']} u={st['unicyclic']} "
                          f"ncomp={st['ncomp']} ncore={nc} "
                          f"rho_core={E0 / nc:.4f} [{row['secs']}s]", flush=True)
    path = out("finiten", tag)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1, ensure_ascii=False)
    return rows, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", default="er", choices=["er", "reg"])
    ap.add_argument("--params", type=float, nargs="+", default=[3.0])
    ap.add_argument("--n", type=int, nargs="+", default=[40, 60, 80])
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--tl", type=float, default=180.0)
    ap.add_argument("--no-phi", action="store_true")
    ap.add_argument("--tag", default="pf_relax_gap.json")
    ap.add_argument("--no-core", action="store_true")
    a = ap.parse_args()
    rows, path = run(a.kind, tuple(a.params), tuple(a.n), a.seeds, a.tl,
                     do_phi=not a.no_phi, tag=a.tag,
                     use_core=not a.no_core)
    print("saved", path, len(rows))


