# -*- coding: utf-8 -*-
"""R191 · 独立二环（桥连接）vs 重叠二环：gap 的 Θ(n) vs O(1) 二分。

R190 证 theta 图（单二环）gap=O(1)≈0.55 恒不随尺寸衰减。本脚本检验：
  链式 k 个 theta（K_{2,3}）以桥（割边）串联 —— 二环彼此"独立"（块分解），
  若 gap ≈ k·0.55 = Θ(n)（线性） ⟹ "独立 ⟹ 优势可加"，
  与 ER 2-核（重叠二环、2-连通无割点）的 gap=O(1)（R185-188）形成对照 ⟹
  "重叠/扩号器 ⟹ 优势局部化"（R75/R186 的精确二分）。

每个 K_{2,3} = 2 hub + 3 叶（E0=1）；桥 = 相邻 theta 的 hub 间加一条割边。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

OUT = out("finiten", "theta_chain_gap.json")


def chain_adj(k):
    """k 个 K_{2,3} 串联：每块顶点 [5i..5i+4]（0,1 为 hub，2,3,4 为叶）；
    桥 = (1, 5i+5)（前块 hub1 连后块 hub0）。"""
    n = 5 * k
    adj = [[] for _ in range(n)]
    def add(u, v):
        adj[u].append(v)
        adj[v].append(u)
    for i in range(k):
        b = 5 * i
        for leaf in (2, 3, 4):
            add(b, b + leaf)      # hub0 - leaf
            add(b + 1, b + leaf)  # hub1 - leaf
        if i < k - 1:
            add(b + 1, 5 * (i + 1))   # 桥：hub1 -> 下一块 hub0
    return adj


def main():
    rows = {}
    print(f"{'k':>4}{'n':>5}{'E0':>5}{'θ_Bethe':>10}{'gap':>9}{'gap/k':>8}")
    for k in (1, 2, 3, 4, 6, 8, 10, 12):
        adj = chain_adj(k)
        n = len(adj)
        edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
        E0 = optimal_deletion_set(n, edges)[0]
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5)[0]
               for s in range(8)]
        th = min(ths)
        gap = E0 - th
        rows[k] = dict(n=n, E0=int(E0), theta_bethe=round(th, 6),
                       gap=round(gap, 6), gap_per_k=round(gap / k, 6))
        print(f"{k:>4}{n:>5}{E0:>5}{th:>10.4f}{gap:>9.4f}{gap/k:>8.4f}",
              flush=True)
    rows["meta"] = dict(note="chain of K23: independent bicycles -> gap linear?")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
