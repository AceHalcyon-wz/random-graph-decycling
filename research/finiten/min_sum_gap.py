# -*- coding: utf-8 -*-
"""第 185 轮 · min-sum 紧性（pseudo-codeword gap）的量级裁决。

## 动机
上界缺口（φ≤θ_RS）的实质 = min-sum 是否渐近紧：θ_Bethe/n → E₀/n？
R139 确认 pseudo-codeword 存在（θ_Bethe<E₀），但 gap = E₀−θ_Bethe 是
o(n)（渐近紧，上界缺口闭合）还是 Θ(n)（不紧，上界缺口真实）未裁决。
R185 探针（n=12/16/20）显示 gap/n 均值 0.019–0.033，gap 绝对值 ~0.4–0.5
**不随 n 增长**，暗示 gap=O(1)（局部短环现象）。本脚本推进到 n=20/24/28
精确 ILP + 多起点 loopy min-sum，裁决 gap 的标度。

用法: python research/finiten/min_sum_gap.py
"""
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges          # noqa: E402
from decycling.paths import out as _out                         # noqa: E402
from research.finiten.bethe_upper_bound import loopy_minsum_bethe  # noqa: E402
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set  # noqa: E402

OUT = _out("finiten", "min_sum_gap.json")


def gap_of(n, c, seeds, ms_seeds):
    gaps = []
    for s in range(seeds):
        rng = np.random.default_rng(5000 + n * 10 + s)
        u, v = sample_er_edges(n, c, rng)
        adj = [[] for _ in range(n)]
        for a, b in zip(u.tolist(), v.tolist()):
            adj[a].append(b)
            adj[b].append(a)
        edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
        E0 = optimal_deletion_set(n, edges)[0]
        ths = [loopy_minsum_bethe(adj, seed=sd, damp=0.5)[0]
               for sd in range(ms_seeds)]
        th = min(ths)
        gaps.append((E0 - th, E0, th))
    return gaps


def main():
    c = 3.0
    rows = {}
    print(f"{'n':>4}{'gap均值':>9}{'gap范围':>18}{'gap/n均值':>11}")
    for n, seeds, ms in ((20, 6, 6), (24, 5, 6), (28, 4, 6)):
        g = gap_of(n, c, seeds, ms)
        gabs = np.array([x[0] for x in g])
        rows[n] = dict(seeds=seeds, gap_mean=float(gabs.mean()),
                       gap_min=float(gabs.min()), gap_max=float(gabs.max()),
                       gap_n_mean=float((gabs / n).mean()))
        print(f"{n:>4}{gabs.mean():>9.3f}"
              f"[{gabs.min():.3f},{gabs.max():.3f}]"
              f"{(gabs / n).mean():>11.4f}", flush=True)
    rows["meta"] = dict(c=c, note="pseudo-codeword gap = E0 - theta_Bethe")
    with open(OUT, "w", encoding="utf-8") as f:
        import json
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
