# -*- coding: utf-8 -*-
"""R190 · theta 图 gap 标度：裁决 R189 的"长环环闭合误差 O(λ^l)"机制。

theta 图 = 两 hub 顶点由 3 条内部不交路相连（cyclomatic number = 2，最小二环）。
E₀(theta_L) = 1 对一切 L（删 1 个 hub 或 1 个内部顶点即伪森林）。

裁决目标：
  H1（R189 loop closure，λ<1）: gap = E₀ − θ_Bethe = 1 − θ_Bethe → 0（L→∞）
       —— 两环长 2L 各贡献 O(λ^{2L}) → 0。
  H2（零温边际，λ=1）: gap → const > 0（不衰减）
       —— 零温 min-sum 消息在长链上不收缩 ⟹ 单环 O(1) 伪码字。

若 H2 成立 ⟹ R189"长环贡献 O(λ^l)=o(1)"在零温失效，gap 的正确机制须另寻
（correlation decay / 无凝聚），不能靠"局部稳定 λ<1"。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

OUT = out("finiten", "theta_gap_scaling.json")


def theta_adj(L):
    """两 hub (0,1) + 三条长 L 的路。顶点编号：hub 0, hub 1；路 p 的内部顶点
    为 2 + p*(L-1) + t (t=0..L-2)。总顶点 3L-1，边 3L。"""
    n = 2 + 3 * (L - 1)
    adj = [[] for _ in range(n)]
    def add(u, v):
        adj[u].append(v)
        adj[v].append(u)
    for p in range(3):
        prev = 0
        for t in range(L):
            if t == L - 1:
                cur = 1
            else:
                cur = 2 + p * (L - 1) + t
            add(prev, cur)
            prev = cur
    return adj


def main():
    rows = {}
    print(f"{'L':>4}{'n':>5}{'E0':>5}{'θ_Bethe':>10}{'gap':>9}")
    for L in (1, 2, 3, 4, 6, 9, 13, 20, 30):
        adj = theta_adj(L)
        n = len(adj)
        edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
        E0 = optimal_deletion_set(n, edges)[0]
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5)[0]
               for s in range(8)]
        th = min(ths)
        gap = E0 - th
        rows[L] = dict(n=n, E0=int(E0), theta_bethe=round(th, 6),
                       gap=round(gap, 6))
        print(f"{L:>4}{n:>5}{E0:>5}{th:>10.4f}{gap:>9.4f}", flush=True)
    rows["meta"] = dict(note="theta gap scaling: H1(lambda<1)->gap->0, "
                             "H2(zero-temp marginal)->gap->const")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
