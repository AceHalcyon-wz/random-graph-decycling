# -*- coding: utf-8 -*-
"""R194 · 桥可加性验证：gap(G1⊕G2) == gap(G1)+gap(G2) 精确？

纸面推导（Ruozzi cover）：桥 e=(u,v) 是割边 ⟹ E0(G)=E0(H1)+E0(H2) 精确；
θ_Bethe(G)=inf_covers E0(Ĝ)/k，桥的 k 重提升是割边 ⟹ E0(Ĝ)=E0(Ĝ1)+E0(Ĝ2) ⟹
θ_Bethe(G)=θ_Bethe(H1)+θ_Bethe(H2) 精确 ⟹ gap 精确可加。

验证：H1=H2=K_{2,3}（hub 0,1；叶 2,3,4），桥连叶 2 -- 叶 7。
预测 gap(G) = 2 × 0.6217 = 1.2434（精确可加）。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

OUT = out("finiten", "bridge_additivity.json")


def k23_adj():
    """K_{2,3}：hub 0,1；叶 2,3,4。"""
    adj = [[] for _ in range(5)]
    for leaf in (2, 3, 4):
        adj[0].append(leaf)
        adj[leaf].append(0)
        adj[1].append(leaf)
        adj[leaf].append(1)
    return adj


def gap_of(adj, seeds=12):
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    E0 = optimal_deletion_set(n, edges)[0]
    th = min(loopy_minsum_bethe(adj, seed=s, damp=0.5)[0]
             for s in range(seeds))
    return E0, th, E0 - th


def main():
    h1 = k23_adj()
    h2 = k23_adj()

    # G = H1 ∪ H2 + 桥 (叶2 -- 叶7)；H2 顶点平移 +5
    n = 10
    adj = [[] for _ in range(n)]
    def add(u, v):
        adj[u].append(v)
        adj[v].append(u)
    for i in range(5):
        for j in h1[i]:
            if i < j:
                add(i, j)
        for j in h2[i]:
            if i < j:
                add(i + 5, j + 5)
    add(2, 7)  # 桥：叶2 -- 叶7

    E1, th1, g1 = gap_of(h1)
    E2, th2, g2 = gap_of(h2)
    EG, thG, gG = gap_of(adj)

    rows = dict(
        H1=dict(E0=int(E1), theta=round(th1, 6), gap=round(g1, 6)),
        H2=dict(E0=int(E2), theta=round(th2, 6), gap=round(g2, 6)),
        G=dict(E0=int(EG), theta=round(thG, 6), gap=round(gG, 6)),
        predict_gap_sum=round(g1 + g2, 6),
        additivity_error=round(gG - (g1 + g2), 6),
    )
    print(json.dumps(rows, indent=1, ensure_ascii=False))
    print(f"gap(G)={gG:.4f}  gap(H1)+gap(H2)={g1+g2:.4f}  "
          f"误差={gG-(g1+g2):+.4f}")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
