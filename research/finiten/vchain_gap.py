# -*- coding: utf-8 -*-
"""R267: F13 五例二分的锐化测试——顶点-割链（割点串联 theta 块）gap 标度。

构造: k 个 K_{2,3} 块, 块 i = hubs (a_i, a_{i+1}) + 3 spokes 全连; 相邻块共享
割点 a_{i+1}。性质: 无桥（每边在 4-环）、有界度 ≤6、但有 1-顶点割 a_2..a_k
（R192"有界度+无桥⟹gap=O(1)"未覆盖顶点割结构）。

裁决: gap(k) = E0 - theta_Bethe 随 k 线性（⟹ 判据须精化为无小割点/扩张型）
还是 O(1)（⟹ 判据通过更锐检验）。ER 2-核无小割（扩张）故两情形下 ER 结论安全。
"""
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path                       # noqa: E402
from research.finiten.bethe_upper_bound import loopy_minsum_bethe  # noqa: E402
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set  # noqa: E402


def vertex_chain_theta(k):
    """k 个 K_{2,3} 块以割点串联。返回 (n, adj)。顶点编号: hubs 0..k, spokes 顺次。"""
    hub = k + 1
    n = hub + 3 * k
    adj = [[] for _ in range(n)]
    for i in range(k):
        a, b = i, i + 1
        for r in range(3):
            w = hub + 3 * i + r
            adj[a].append(w)
            adj[w].append(a)
            adj[b].append(w)
            adj[w].append(b)
    return n, adj


def edges_of(adj):
    return [(i, j) for i in range(len(adj)) for j in adj[i] if i < j]


def main():
    rows = {}
    print(f"{'k':>2}{'n':>4}{'E0':>4}{'th_min':>8}{'th_med':>8}{'gap':>7}{'gap/k':>7}{'gap/n*1000':>11}")
    for k in range(2, 11):
        n, adj = vertex_chain_theta(k)
        E0 = optimal_deletion_set(n, edges_of(adj))[0]
        seeds = 120
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5, iters=40000)[0]
               for s in range(seeds)]
        th_min = min(ths)
        th_med = float(np.median(ths))
        gap = E0 - th_min
        print(f"{k:>2}{n:>4}{E0:>4}{th_min:>8.4f}{th_med:>8.4f}{gap:>7.3f}"
              f"{gap/k:>7.3f}{gap/n*1000:>11.2f}", flush=True)
        rows[k] = dict(n=n, E0=E0, th_min=th_min, th_med=th_med, gap=gap,
                       seeds=seeds)
    rows["meta"] = dict(note="vertex-cut chain of K_{2,3} blocks; "
                             "bridgeless, Delta<=6, 1-vertex-cuts at shared hubs")
    import json
    p = out_path("finiten", "vchain_gap.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print("->", p)


if __name__ == "__main__":
    main()
