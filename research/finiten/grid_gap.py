# -*- coding: utf-8 -*-
"""R192b · 2D 网格（稀疏+无桥+girth=4）gap 标度：裁决"girth Θ(log n)"是否必须。

网格 = 稀疏（度 4）+ 无桥 + girth=4（O(1)，非局部树状，Θ(n) 个 4-环）。
若 gap(网格)=Θ(n) ⟹ "稀疏+无桥"不充分，gap=O(1) 还需 girth Θ(log n)（局部树状）；
若 gap(网格)=O(1) ⟹ "稀疏+无桥"充分，girth 无关。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

OUT = out("finiten", "grid_gap.json")


def grid_adj(a, b):
    n = a * b
    adj = [[] for _ in range(n)]
    def add(u, v):
        adj[u].append(v)
        adj[v].append(u)
    for i in range(a):
        for j in range(b):
            v = i * b + j
            if i + 1 < a:
                add(v, (i + 1) * b + j)
            if j + 1 < b:
                add(v, i * b + j + 1)
    return adj


def main():
    rows = {}
    print(f"{'grid':>8}{'n':>5}{'E0':>5}{'θ_Bethe':>10}{'gap':>9}{'gap/n':>8}")
    for (a, b) in ((3, 3), (3, 4), (4, 4), (4, 5), (5, 5), (4, 6)):
        adj = grid_adj(a, b)
        n = len(adj)
        edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
        E0 = optimal_deletion_set(n, edges)[0]
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5)[0]
               for s in range(8)]
        th = min(ths)
        gap = E0 - th
        rows[f"{a}x{b}"] = dict(n=n, E0=int(E0), theta_bethe=round(th, 6),
                                gap=round(gap, 6), gap_n=round(gap / n, 6))
        print(f"{a}x{b:>3}{n:>5}{E0:>5}{th:>10.4f}{gap:>9.4f}{gap/n:>8.4f}",
              flush=True)
    rows["meta"] = dict(note="grid gap: sparse+bridge-less+girth4 -> gap scaling?")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
