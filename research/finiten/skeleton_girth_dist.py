# -*- coding: utf-8 -*-
"""R674: 骨架 girth 分布随 n 的收敛 —— min δ=O(1) a.a.s. 的数据支撑。

R586-A 严格界 min δ<=2log2|B|+3=O(log n), R655 数值 min δ∈{1,2}。本脚本测
girth 分布(girth=1/2/>=3)随 n 的收敛, 看 P(girth<=2) 是否 →1 (a.a.s.)。
用法: python research/finiten/skeleton_girth_dist.py
"""
import sys, math, json
from collections import defaultdict
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.graphthy import graphs as gph
from decycling.paths import out as out_path
from research.finiten.skeleton_girth import skeleton_girth


def main():
    rng = np.random.default_rng(20260907)
    res = {}
    for n in (400, 800, 1600, 3200, 6400):
        gh = []
        for _ in range(20):
            ei, ej = gph.sample_er_edges(n, 3.0, rng)
            alive, _, _, _, deg_core = gph.two_core_np(n, ei, ej)
            cei, cej = ei[alive[ei] & alive[ej]], ej[alive[ei] & alive[ej]]
            adj = defaultdict(list)
            for a, b in zip(cei.tolist(), cej.tolist()):
                adj[a].append(b); adj[b].append(a)
            alive_ids = [v for v in range(n) if alive[v]]
            gh_val, B = skeleton_girth(adj, deg_core, alive_ids)
            gh.append(gh_val)
        gh = np.array([x for x in gh if x >= 0])
        f1 = float((gh == 1).mean()); f2 = float((gh == 2).mean()); f3 = float((gh >= 3).mean())
        res[str(n)] = {"girth1": f1, "girth2": f2, "girth_ge3": f3}
        print(f"n={n}: P(girth=1)={f1:.2f} P(girth=2)={f2:.2f} P(girth>=3)={f3:.2f} "
              f"P(girth<=2)={f1+f2:.2f}", flush=True)
    p = out_path("finiten", "skeleton_girth_dist.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
