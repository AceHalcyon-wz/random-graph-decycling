# -*- coding: utf-8 -*-
"""R199 · 正则图（大 girth）min-sum gap 标度：验证 Macris-Vuffray 机制。

R198 判定 Macris-Vuffray 大 girth 模板更适用正则图（girth Θ(log n)）：
  预测 gap = E0−θ_Bethe → 0（超指数，非 ER 的 O(1) 短环贡献）。
裁决：d=4 正则图（girth Θ(log n)，无 O(1) 短环）的 gap 是否随 n 衰减（→0），
  对照 ER 2-核（girth O(1)，gap=O(1)≈0.3–0.5）。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_regular_edges
from decycling.paths import out
from research.finiten.bethe_upper_bound import loopy_minsum_bethe
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

OUT = out("finiten", "regular_gap.json")


def main():
    d = 4
    rows = {}
    print(f"{'n':>4}{'E0':>6}{'θ_Bethe':>10}{'gap':>9}{'gap/n':>8}")
    for n, seeds in ((12, 6), (14, 5), (16, 4), (18, 3), (20, 3)):
        gaps = []
        for s in range(seeds):
            rng = np.random.default_rng(8000 + n * 10 + s)
            u, v = sample_regular_edges(n, d, rng)
            adj = [[] for _ in range(n)]
            for a, b in zip(u.tolist(), v.tolist()):
                adj[a].append(b)
                adj[b].append(a)
            edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
            E0 = optimal_deletion_set(n, edges)[0]
            th = min(loopy_minsum_bethe(adj, seed=sd, damp=0.5)[0]
                     for sd in range(8))
            gaps.append((E0, th, E0 - th))
        gabs = np.array([x[2] for x in gaps])
        rows[n] = dict(seeds=seeds,
                       E0_mean=float(np.mean([x[0] for x in gaps])),
                       theta_mean=float(np.mean([x[1] for x in gaps])),
                       gap_mean=float(gabs.mean()),
                       gap_min=float(gabs.min()),
                       gap_n=float((gabs / n).mean()))
        print(f"{n:>4}{rows[n]['E0_mean']:>6.2f}{rows[n]['theta_mean']:>10.4f}"
              f"{gabs.mean():>9.4f}{(gabs / n).mean():>8.4f}", flush=True)
    rows["meta"] = dict(d=d, note="regular graph min-sum gap: large girth -> gap->0?")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
