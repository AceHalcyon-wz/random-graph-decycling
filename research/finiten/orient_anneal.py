# -*- coding: utf-8 -*-
"""
R750+  F15-A：CoreHD 基线 + 定向模拟退火（攻 u_inf - E0 的 0.006 缺口）

目标量：Phi(sigma) = #{v : outdeg_sigma(v) >= 2}（= E0 的精确目标，F16-A）
  baseline  = CoreHD（删当前核最大度 + 剥叶）⟹ 期望 0.1405-0.1413（u_inf(3)=0.14072）
  改进器    = 在同一图上对定向做 Metropolis 翻边退火（允许平台/上行以逃逸局部最优）

证书纪律（D-47）：任何 Phi 结果都用**独立并查集**核验 G-S 每分量 <=1 环。
"""
import os, sys, json, time, heapq
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
from decycling.graphthy import graphs as G  # noqa


def corehd(n, ei, ej):
    """返回 (alive_after, deleted_mask, deg_final)。CoreHD = 删当前核最大度 + 立即剥叶。"""
    alive, ae, n_core, m_core, deg_core = G.two_core_np(n, ei, ej)
    deg = deg_core.astype(np.int64).copy()
    cnt = np.bincount(np.concatenate([ei, ej]), minlength=n)
    start = np.zeros(n + 1, dtype=np.int64)
    np.cumsum(cnt, out=start[1:])
    src = np.concatenate([ei, ej])
    eid = np.concatenate([np.arange(len(ei)), np.arange(len(ei))])
    order = np.argsort(src, kind="stable")
    nbr = eid[order]  # 顶点 v 的邻居边索引 nbr[start[v]:start[v+1]]
    nbrv = np.concatenate([ej, ei])[order]
    heap = [(-int(deg[v]), int(v)) for v in np.flatnonzero(alive)]
    heapq.heapify(heap)
    deleted = np.zeros(n, dtype=bool)
    stack = []
    while heap:
        d, v = heapq.heappop(heap)
        if not alive[v]:
            continue
        if -d != deg[v]:
            heapq.heappush(heap, (-int(deg[v]), v))
            continue
        if deg[v] <= 1:
            break
        deleted[v] = True
        alive[v] = False
        stack = list(nbrv[start[v]:start[v + 1]])
        while stack:
            u = int(stack.pop())
            if not alive[u]:
                continue
            deg[u] -= 1
            if deg[u] <= 1:
                alive[u] = False
                for w in nbrv[start[u]:start[u + 1]]:
                    if alive[w]:
                        stack.append(int(w))
    return alive, deleted, deg


def orient_from_corehd(n, ei, ej, alive0, deleted):
    """被删顶点的存活邻边朝向被删端；保留森林用 BFS 父边定向（保证 outdeg<=1）。"""
    tail = np.zeros(len(ei), dtype=np.int64)
    da = deleted[ei]; db = deleted[ej]
    tail[da] = ei[da]
    tail[db & ~da] = ej[db & ~da]
    both_del = da & db
    tail[both_del] = np.minimum(ei[both_del], ej[both_del])
    both_kept = (~da) & (~db)
    if both_kept.any():
        u = ei[both_kept]; v = ej[both_kept]
        adj = [[] for _ in range(n)]
        for x, y in zip(u.tolist(), v.tolist()):
            adj[x].append(y); adj[y].append(x)
        par = -np.ones(n, dtype=np.int64)
        seen = np.zeros(n, dtype=bool)
        for root in v.tolist():
            if seen[root]:
                continue
            seen[root] = True
            par[root] = -1
            stack = [root]
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if not seen[y]:
                        seen[y] = True
                        par[y] = x
                        stack.append(y)
        pu = par[u]; pv = par[v]
        # 边 (u,v)：tail = 子端；u 是子 ⟺ par[u]==v
        ischild_u = (pu == v)
        ischild_v = (pv == u)
        tail[both_kept] = np.where(ischild_u, u, np.where(ischild_v, v, np.minimum(u, v)))
    return tail


def local_anneal(n, ei, ej, tail0, alive_ok, steps=400000, T0=0.9, T1=0.02, seed=0, report=None):
    """Metropolis 翻边：Phi = #{outdeg>=2}。只在核心边上操作（保留集含全部核）。"""
    rng = np.random.default_rng(seed)
    tail = tail0.astype(np.int64).copy()
    head = np.where(tail == ei, ej, ei)
    outdeg = np.bincount(tail, minlength=n).astype(np.int64)
    bad = (outdeg >= 2)
    phi = int(bad.sum())
    best_phi, best_tail = phi, tail.copy()
    m = len(ei)
    invT0, invT1 = 1.0 / T0, 1.0 / T1
    for s in range(steps):
        T = 1.0 / (invT0 + (invT1 - invT0) * s / steps)
        i = int(rng.integers(0, m))
        t, h = tail[i], head[i]
        ot, oh = outdeg[t], outdeg[h]
        delta = (1 if (ot - 1) >= 2 else 0) - (1 if ot >= 2 else 0) \
            + (1 if (oh + 1) >= 2 else 0) - (1 if oh >= 2 else 0)
        if delta <= 0 or rng.random() < np.exp(-delta / T):
            tail[i], head[i] = h, t
            outdeg[t] = ot - 1
            outdeg[h] = oh + 1
            phi += delta
            if phi < best_phi:
                best_phi, best_tail = phi, tail.copy()
                if report is not None:
                    report.append((s, phi))
    return best_tail, best_phi


def verify(n, u, v, keep):
    kv = np.flatnonzero(keep)
    idx = -np.ones(n, dtype=np.int64); idx[kv] = np.arange(len(kv))
    parent = np.arange(len(kv))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    mask = keep[u] & keep[v]
    eu, ev = u[mask], v[mask]
    # 先并查集
    rx_list, ry_list = idx[eu].tolist(), idx[ev].tolist()
    for x, y in zip(rx_list, ry_list):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry
    roots = np.array([find(i) for i in range(len(kv))])
    v_per = np.bincount(roots, minlength=len(kv))
    eroots = roots[idx[eu]]
    e_per = np.bincount(eroots, minlength=len(kv))
    c = e_per - v_per + 1            # 逐分量 cyclomatic number（并查集连通 + 边数）
    ncyc = int((c == 1).sum())
    return bool(c.max(initial=0) <= 1), int(c.max(initial=0)), ncyc


def run(n, c, seed, steps=300000):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    ei, ej = G.sample_er_edges(n, c, rng)
    alive, deleted, deg = corehd(n, ei, ej)
    n_core = int(G.two_core_np(n, ei, ej)[2])
    k0 = int(deleted.sum())
    # 保留集必须是无圈森林（CoreHD 的保证）
    ok_f, ne_f, nv_f, nc_f = G.is_forest(ei.astype(np.int32), ej.astype(np.int32), ~deleted)
    tail0 = orient_from_corehd(n, ei, ej, alive, deleted)
    od0 = np.bincount(tail0, minlength=n)
    phi0 = int((od0 >= 2).sum())
    # 退火（在删除集之外的定向空间）
    best_tail, best_phi = local_anneal(n, ei, ej, tail0, alive, steps=steps, seed=seed + 5)
    S = np.zeros(n, dtype=bool)
    S[np.flatnonzero(np.bincount(best_tail, minlength=n) >= 2)] = True
    ok, mxc, ncyc = verify(n, ei, ej, ~S)
    res = {"n": n, "c": c, "seed": seed, "n_core": n_core,
           "corehd_k": k0, "corehd_k_n": k0 / n,
           "orient0_phi": phi0, "orient0_phi_n": phi0 / n,
           "anneal_phi": int(best_phi), "anneal_phi_n": best_phi / n,
           "anneal_phi_core": best_phi / n_core,
           "corehd_forest_ok": bool(ok_f),
           "verify_ok": ok, "verify_maxcyc": mxc, "verify_ncyc": ncyc,
           "seconds": time.time() - t0}
    return res


def main():
    ns = [int(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else ["50000"])]
    cs = [float(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["3"])]
    seeds = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["1"])]
    steps = int(sys.argv[4]) if len(sys.argv) > 4 else 300000
    out = []
    for c in cs:
        for n in ns:
            for s in seeds:
                r = run(n, c, s, steps)
                out.append(r)
                print(json.dumps(r, indent=1))
    p = os.path.join(ROOT, "decycling_results", "finiten", "orient_anneal.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump({"runs": out}, f, indent=1)
    print("saved", p)


if __name__ == "__main__":
    main()
