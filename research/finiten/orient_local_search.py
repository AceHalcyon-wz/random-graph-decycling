# -*- coding: utf-8 -*-
"""
R749+  F15 决议性实验：定向局部搜索最小化 Phi(sigma)=#{v: outdeg_sigma(v)>=2}

数学依据（F16-A，R744 暴力钉死）：
    E0(G) = min over orientations sigma of #{v: outdeg(v) >= 2}
且 G-C 是森林（C = 2-核）、E0(G) = E0(C) ⟹ 只在核上做定向即得合法证书：
    S = {v in C : outdeg_C(v) >= 2}  ⟹  G - S 是伪森林（每分量 <=1 环）。

再由 R404-A（phi - E0 <= nu = O(n/log n)）⟹ |S|/n + o(1) 是 phi/n 的**构造性上界**。
比较对象：流体制 u_inf(3)=0.14072（度基规则，R740 独立复现 0.1405-0.1413）；
真值锚点 θ_RS(3)=0.13480 / E0_norm(R405 ILP) ρ_core≈0.173-0.175。

局部算子的精确差分：边 i 由 t->h 翻为 h->t 时
    ΔPhi = -1[outdeg(t)=2] + 1[outdeg(h)=1]
（o_t=2 且 o_h≠1 时 ΔPhi=-1）。
"""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
from decycling.graphthy import graphs as G  # noqa


def build_core(n, c, seed):
    rng = np.random.default_rng(seed)
    ei, ej = G.sample_er_edges(n, c, rng)
    alive, ae, n_core, m_core, deg_core = G.two_core_np(n, ei, ej)
    a = ei[ae].astype(np.int64)
    b = ej[ae].astype(np.int64)
    return n, alive, a, b, deg_core


def edge_adjacency(n, a, b):
    """每顶点 incident 边索引（CSR）"""
    src = np.concatenate([a, b])
    eid = np.concatenate([np.arange(len(a)), np.arange(len(a))])
    # 度累积由外部 bincount 重建
    deg = np.bincount(src, minlength=n)
    start = np.zeros(n + 1, dtype=np.int64)
    np.cumsum(deg, out=start[1:])
    order = np.argsort(src, kind="stable")
    return start, eid[order]


def init_orient(deg, a, b, mode, rng):
    """tail 选择：'high' 尾部取度大者；'rand' 随机；返回 tail 顶点数组"""
    if mode == "high":
        cond = deg[a] >= deg[b]
        tail = np.where(cond, a, b)
    elif mode == "low":
        cond = deg[a] <= deg[b]
        tail = np.where(cond, a, b)
    else:
        pick = rng.integers(0, 2, size=len(a)).astype(bool)
        tail = np.where(pick, a, b)
    return tail


def head_of(a, b, tail):
    return np.where(tail == a, b, a)


def local_search(n, a, b, tail, start, eid, rounds=10, max_iter=2000000):
    """1-翻局部搜索：反复找 outdeg(t)=2 且 outdeg(h)!=1 的边"""
    head = head_of(a, b, tail)
    outdeg = np.bincount(tail, minlength=n).astype(np.int64)
    inq = np.zeros(len(a), dtype=bool)
    stack = list(range(len(a)))
    inq[:] = True
    it = 0
    while stack:
        i = stack.pop()
        inq[i] = False
        it += 1
        if it > max_iter:
            break
        t, h = tail[i], head[i]
        if outdeg[t] == 2 and outdeg[h] != 1:
            # flip
            tail[i], head[i] = h, t
            outdeg[t] -= 1
            outdeg[h] += 1
            for v in (t, h):
                for j in eid[start[v]:start[v + 1]]:
                    if not inq[j]:
                        inq[j] = True
                        stack.append(j)
    return tail, head, outdeg


def phi_of(outdeg, alive):
    return int(np.count_nonzero((outdeg >= 2) & alive))


def verify_pseudoforest(n, u, v, keep):
    """独立并查集：判 G[keep] 每分量 <=1 环；返回 (ok, max_cycle_per_comp, ncomp)"""
    idx = -np.ones(n, dtype=np.int64)
    kv = np.flatnonzero(keep)
    idx[kv] = np.arange(len(kv))
    parent = np.arange(len(kv))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    mask = keep[u] & keep[v]
    eu, ev = u[mask], v[mask]
    ecount = np.zeros(len(kv), dtype=np.int64)
    for x, y in zip(idx[eu].tolist(), idx[ev].tolist()):
        rx, ry = find(x), find(y)
        if rx == ry:
            ecount[rx] += 1  # 多余边 = 独立环
        else:
            parent[rx] = ry
    roots = np.array([find(i) for i in range(len(kv))])
    edges_per = np.bincount(roots, minlength=len(kv))
    verts_per = np.bincount(roots, minlength=len(kv))
    cyc = edges_per - verts_per + 1
    return bool(cyc.max(initial=0) <= 1), cyc.max(initial=0), int((verts_per > 0).sum())


def run(n, c, seed, verbose=True):
    t0 = time.time()
    n, alive, a, b, deg = build_core(n, c, seed)
    n_core = int(alive.sum())
    start, eid = edge_adjacency(n, a, b)
    res = {"n": n, "c": c, "seed": seed, "n_core": n_core, "m_core": int(len(a))}
    best = None
    rng = np.random.default_rng(seed * 7919 + 13)
    for mode in ("high", "rand", "low", "rand"):
        tail = init_orient(deg, a, b, mode, rng)
        tail = tail.astype(np.int64).copy()
        tail, head, outdeg = local_search(n, a, b, tail, start, eid)
        S = (outdeg >= 2) & alive
        k = int(S.sum())
        if best is None or k < best["k"]:
            ok, maxcyc, ncomp = verify_pseudoforest(n, a, b, alive & ~S)
            best = {"k": int(k), "mode": mode, "verify_ok": bool(ok),
                    "maxcyc": int(maxcyc), "ncomp": int(ncomp)}
        if verbose:
            print("  mode=%s k=%d k/n=%.5f k/ncore=%.5f  [%.1fs]" % (
                mode, k, k / n, k / n_core, time.time() - t0))
    res.update(best)
    res["ratio_n"] = best["k"] / n
    res["ratio_core"] = best["k"] / n_core
    res["seconds"] = time.time() - t0
    return res


def main():
    ns = [int(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else ["20000", "100000"])]
    cs = [float(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["3"])]
    seeds = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["1", "2"])]
    out = []
    for c in cs:
        for n in ns:
            for s in seeds:
                print("n=%d c=%g seed=%d" % (n, c, s))
                out.append(run(n, c, s))
    p = os.path.join(ROOT, "decycling_results", "finiten", "orient_local_search.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump({"runs": out}, f, indent=1)
    print("saved", p)
    for r in out:
        print("n=%d c=%g seed=%d k/n=%.5f k/ncore=%.5f ok=%s" % (
            r["n"], r["c"], r["seed"], r["ratio_n"], r["ratio_core"], r["verify_ok"]))


if __name__ == "__main__":
    main()
