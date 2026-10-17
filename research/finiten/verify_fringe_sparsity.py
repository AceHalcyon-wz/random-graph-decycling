# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 EXH-6：fringe / kernel 两段结构的稀疏性剖面（W1′ 的假设验证 = GAP-14 的数值面）。

背景（R997 的 T1/T2 分工 + R874/R885-A）：
  · fringe 段要用 Shearer 型界 ⟹ 需 fringe 上"局部稀疏/uncrowded"（每 s-集内极小双圈结构极少）；
  · kernel 段（剥 k-2 链后 min deg ≥ 3 的核心）预期**稠密**（H_G 在其中指数集中）⟹ 该段不能用 Shearer。
本任务在大 n（n = 500, 1000, 2000；c = 3）上**分区域经验刻画**：
  ① 2-核 / fringe / kernel / 链 的规模与度剖面；
  ② 随机 s-集（s = 4..12，各 2000 个）落在 **fringe** / **kernel** 内时，"诱导子图是伪森林"的频率；
     fringe 侧应 →1（慢衰减）而 kernel 侧应明显 <1 ⟹ 直接量化两段的"稀疏性差"；
  ③ fringe 连通分量的挂边数（应恒为 1，与 R962(S3)/§2.5 一致）。
用法: python research/finiten/verify_fringe_sparsity.py [c] [ns_csv] [samples] [tag]
输出：decycling_results/finiten/verify_fringe_sparsity_<tag>.json
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402


def peel_to_core(n, adj):
    """返回 (2-核顶点集, 剥叶序)"""
    deg = np.array([len(a) for a in adj])
    alive = np.ones(n, dtype=bool)
    changed = True
    while changed:
        changed = False
        for v in range(n):
            if alive[v] and deg[v] < 2:
                alive[v] = False
                changed = True
                for w in adj[v]:
                    if alive[w]:
                        deg[w] -= 1
                deg[v] = 0
    return alive


def peel_kernel(n, adj, core_alive):
    """2-核的 kernel：**抑制度-2 链**（把度-2 顶点删掉并把其两个邻居连边，允许重边），
    直到剩余（多重）图最小度 ≥ 3。返回 (kernel_alive, chain_alive)。
    注（D-16 级修正）：kernel ≠ 3-核；c=3 时 3-核为空而 kernel 仍为 Θ(n)（R894-A：n_K ≈ 0.536n）。"""
    adjm = {v: {} for v in range(n) if core_alive[v]}

    def add(u, w, c=1):
        if u == w:
            return
        adjm[u][w] = adjm[u].get(w, 0) + c
        adjm[w][u] = adjm[w].get(u, 0) + c

    for (v, ws) in ((v, [w for w in adj[v] if core_alive[w]]) for v in range(n)
                    if core_alive[v]):
        for w in ws:
            if v < w:
                add(v, w)
    kernel = set(adjm.keys())
    # 反复消去度 <3 的顶点（度按多重图计）
    stack = [v for v in kernel if sum(adjm[v].values()) < 3]
    while stack:
        v = stack.pop()
        if v not in kernel:
            continue
        if sum(adjm[v].values()) >= 3:
            continue
        nb = list(adjm[v].keys())
        # 断开 v
        for w in nb:
            del adjm[w][v]
        del adjm[v]
        kernel.discard(v)
        if len(nb) == 2:                     # 抑制：把邻居连起来（多重）
            add(nb[0], nb[1], 1)
            for w in (nb[0], nb[1]):
                if w in kernel and sum(adjm[w].values()) < 3:
                    stack.append(w)
        elif len(nb) == 1:
            if nb[0] in kernel and sum(adjm[nb[0]].values()) < 3:
                stack.append(nb[0])
    kernel_alive = np.zeros(n, dtype=bool)
    for v in kernel:
        kernel_alive[v] = True
    chain = core_alive & ~kernel_alive
    return kernel_alive, chain


def pf_ok(n, edges, verts):
    """给定顶点集 verts（全局标签），判断其诱导子图是否伪森林。"""
    s = set(verts)
    sub = [(i, j) for (i, j) in edges if i in s and j in s]
    idx = {v: k for k, v in enumerate(verts)}
    parent = list(range(len(verts)))
    vs = [1] * len(verts)
    es = [0] * len(verts)

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for (a, b) in sub:
        ra, rb = find(idx[a]), find(idx[b])
        if ra == rb:
            es[ra] += 1
            if es[ra] > vs[ra]:
                return False
        else:
            parent[ra] = rb
            vs[rb] += vs[ra]
            es[rb] += es[ra] + 1
            if es[rb] > vs[rb]:
                return False
    return True


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    ns = [int(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else "500,1000")]
    samp = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    tag = sys.argv[4] if len(sys.argv) > 4 else f"c{c}"
    ss = [0.1, 0.2, 0.3, 0.5, 0.7, 0.9]      # 相对**区域规模**的比例（线性尺度；小 s(≤12) 在稀疏图内
    #                                           诱导边数 ≈0 ⟹ 判据空洞化，见 R1001 的口径修正）
    rep = {"task": "EXH-6", "c": c, "ss": ss, "rows": []}
    for n in ns:
        rng = np.random.default_rng(31337 + n)
        u, v = sample_er_edges(n, c, rng)
        edges = list(dict.fromkeys([tuple(sorted((int(a), int(b))))
                                    for a, b in zip(u.tolist(), v.tolist())]))
        adj = [[] for _ in range(n)]
        for (a, b) in edges:
            adj[a].append(b)
            adj[b].append(a)
        core_alive = peel_to_core(n, adj)
        kernel, chain = peel_kernel(n, adj, core_alive)
        fringe_v = [i for i in range(n) if not core_alive[i]]
        kernel_v = [i for i in range(n) if kernel[i]]
        row = {"n": n, "m": len(edges), "n_core": int(core_alive.sum()),
               "n_fringe": len(fringe_v), "n_kernel": len(kernel_v),
               "n_chain": int(chain.sum()),
               "mean_deg_fringe": float(np.mean([len(adj[x]) for x in fringe_v]))
               if fringe_v else None,
               "mean_deg_kernel": float(np.mean([len(adj[x]) for x in kernel_v]))
               if kernel_v else None,
               "p_pf_fringe": {}, "p_pf_kernel": {}}
        for s in ss:
            if len(fringe_v) >= s:
                okf = sum(1 for _ in range(samp)
                          if pf_ok(n, edges, list(rng.choice(fringe_v, s, replace=False))))
                row["p_pf_fringe"][s] = okf / samp
            if len(kernel_v) >= s:
                okk = sum(1 for _ in range(samp)
                          if pf_ok(n, edges, list(rng.choice(kernel_v, s, replace=False))))
                row["p_pf_kernel"][s] = okk / samp
        rep["rows"].append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    # 判读
    verdicts = []
    for r in rep["rows"]:
        f = r["p_pf_fringe"]
        k = r["p_pf_kernel"]
        verdicts.append({"n": r["n"],
                         "fringe_ge_kernel_all_s": all(f.get(s, 1.0) >= k.get(s, 0.0)
                                                       for s in ss),
                         "fringe_pf_at_s12": f.get(12), "kernel_pf_at_s12": k.get(12)})
    rep["verdicts"] = verdicts
    rep["ok"] = all(v["fringe_ge_kernel_all_s"] for v in verdicts)
    p_out = out("finiten", f"verify_fringe_sparsity_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 50)
    print(json.dumps({"ok": rep["ok"], "verdicts": verdicts, "out": p_out},
                     ensure_ascii=False))


if __name__ == "__main__":
    main()
