# -*- coding: utf-8 -*-
"""
R752+  F15-B：伪森林规则的"反删 boost"（推广 R740 的森林规则）

集合级局部搜索：A = 保留集（须 G[A] 伪森林），S = 删除集。
把 t in S 加回 A 的**可行充要条件**：
    设 t 在 A 中的邻居落在 j 个不同分量，其中 #tree 个是树分量，k = deg_A(t)。
    合并后 cyclomatic = k − #tree，故可行 ⟺ k ≤ #tree + 1
    （k = #tree：合并成树；k = #tree+1：合并成单环分量）。
对照：R740 的森林规则 = 只允许 k = 1 且邻居分量全为树（严格更弱）⟹ 增益 o(1)。
本脚本从 CoreHD 解出发，反复做上述加法（只在 |S| 减少的合法方向上走），
末了用**独立并查集**核验 G[A] 逐分量 cyclomatic <= 1。
"""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
from decycling.graphthy import graphs as G  # noqa
import importlib.util
spec = importlib.util.spec_from_file_location("oa", os.path.join(HERE, "orient_anneal.py"))
oa = importlib.util.module_from_spec(spec); spec.loader.exec_module(oa)


def unboost(n, ei, ej, A0, rounds=50, seed=0):
    """A0: bool mask 保留集（须为伪森林）。返回 (A, n_added, trace)"""
    rng = np.random.default_rng(seed)
    A = A0.copy()
    S = np.flatnonzero(~A)
    orders = np.argsort(np.concatenate([ei, ej]))
    src = np.concatenate([ei, ej])
    dst = np.concatenate([ej, ei])
    cnt = np.bincount(src, minlength=n)
    start = np.zeros(n + 1, dtype=np.int64); np.cumsum(cnt, out=start[1:])
    nbr = dst[orders]  # 顶点 v 的邻居
    # 并查集 + 逐分量 e, v
    parent = np.arange(n)
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    ev = np.zeros(n, dtype=np.int64)   # e_i
    vv = np.ones(n, dtype=np.int64)    # v_i
    vv[~A] = 0
    for x, y in zip(ei[A[ei] & A[ej]].tolist(), ej[A[ei] & A[ej]].tolist()):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry
            ev[ry] += ev[rx] + 1
            vv[ry] += vv[rx]
        else:
            ev[ry] += 1
    n_added = 0
    trace = []
    for it in range(rounds):
        order = rng.permutation(len(S))
        added_now = 0
        for idx in order:
            t = int(S[idx])
            if A[t]:
                continue
            nb = nbr[start[t]:start[t + 1]]
            nb = nb[A[nb]]
            if nb.size == 0:
                continue
            roots = np.array([find(int(x)) for x in nb])
            uniq = np.unique(roots)
            k = int(nb.size)
            ntree = int(sum(1 for r in uniq if ev[r] == vv[r] - 1))
            if k <= ntree + 1:
                A[t] = True
                vv[t] = 1; ev[t] = 0
                r0 = find(t)
                for r in uniq:
                    rr = find(int(r))
                    if rr != r0:
                        parent[rr] = r0
                        ev[r0] += ev[rr]; vv[r0] += vv[rr]
                ev[r0] += k
                added_now += 1
        n_added += added_now
        trace.append(added_now)
        if added_now == 0:
            break
    return A, n_added, trace


def run(n, c, seed):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    ei, ej = G.sample_er_edges(n, c, rng)
    alive, deleted, deg = oa.corehd(n, ei, ej)
    k0 = int(deleted.sum())
    A0 = ~deleted
    ok0, ne0, nv0, nc0 = G.is_forest(ei.astype(np.int32), ej.astype(np.int32), A0)
    A, n_added, trace = unboost(n, ei, ej, A0, rounds=60, seed=seed + 3)
    k1 = int((~A).sum())
    ok, mxc, ncyc = oa.verify(n, ei, ej, A)
    res = {"n": n, "c": c, "seed": seed, "corehd_k": k0, "corehd_k_n": k0 / n,
           "corehd_forest_ok": bool(ok0),
           "boost_k": k1, "boost_k_n": k1 / n, "added": int(n_added),
           "gain": k0 - k1, "gain_frac": (k0 - k1) / k0,
           "verify_ok": ok, "verify_maxcyc": mxc, "trace": trace[:20],
           "seconds": time.time() - t0}
    return res


def main():
    ns = [int(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else ["20000"])]
    cs = [float(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["3"])]
    seeds = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["1"])]
    out = []
    for c in cs:
        for nn in ns:
            for s in seeds:
                r = run(nn, c, s); out.append(r)
                print(json.dumps(r, indent=1))
    p = os.path.join(ROOT, "decycling_results", "finiten", "unboost_pf.json")
    with open(p, "w") as f:
        json.dump({"runs": out}, f, indent=1)
    print("saved", p)


if __name__ == "__main__":
    main()
