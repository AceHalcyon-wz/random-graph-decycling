# -*- coding: utf-8 -*-
"""R192 · K_n（最稠密 2-连通）gap 标度：检验"2-连通 ⟹ O(1)"是否被稠密图推翻。

R191 二分：桥分离二环 gap=Θ(n)、ER 2-核 gap=O(1)，归因于"重叠/扩号器"。
但 K_n 是最稠密 2-连通图（每点在 Θ(n) 个双环），若 gap(K_n)=Θ(n) ⟹
"2-连通/扩号器"不是 gap=O(1) 的判据，真正判据是**稀疏（局部树状）**。
E₀(K_n)=n−3（留 K3 三角）。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

OUT = out("finiten", "kn_gap.json")


def kn_adj(n):
    adj = [[j for j in range(n) if j != i] for i in range(n)]
    return adj


def main():
    rows = {}
    print(f"{'n':>4}{'E0':>5}{'θ_Bethe':>10}{'gap':>9}{'gap/n':>8}")
    for n in (4, 5, 6, 7, 8, 9, 10):
        adj = kn_adj(n)
        edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
        E0 = optimal_deletion_set(n, edges)[0]
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5)[0]
               for s in range(8)]
        th = min(ths)
        gap = E0 - th
        rows[n] = dict(n=n, E0=int(E0), theta_bethe=round(th, 6),
                       gap=round(gap, 6), gap_n=round(gap / n, 6))
        print(f"{n:>4}{E0:>5}{th:>10.4f}{gap:>9.4f}{gap/n:>8.4f}", flush=True)
    rows["meta"] = dict(note="K_n gap scaling: dense 2-connected -> gap Theta(n)?")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
