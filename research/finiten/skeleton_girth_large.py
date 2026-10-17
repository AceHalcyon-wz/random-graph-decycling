# -*- coding: utf-8 -*-
"""R655: 骨架 girth=2 的 a.a.s. 数值确认（n 到 1600/3200）。"""
import sys, math, json
from collections import defaultdict
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.graphthy import graphs as gph
from decycling.paths import out as out_path
from research.finiten.skeleton_girth import skeleton_girth, girth_G


def main():
    rng = np.random.default_rng(20260907)
    res = {}
    for n in (1600, 3200):
        gh = []; gg = []; bs = []
        for _ in range(20):
            ei, ej = gph.sample_er_edges(n, 3.0, rng)
            alive, _, _, _, deg_core = gph.two_core_np(n, ei, ej)
            cei, cej = ei[alive[ei] & alive[ej]], ej[alive[ei] & alive[ej]]
            adj = defaultdict(list)
            for a, b in zip(cei.tolist(), cej.tolist()):
                adj[a].append(b); adj[b].append(a)
            alive_ids = [v for v in range(n) if alive[v]]
            gh_val, B = skeleton_girth(adj, deg_core, alive_ids)
            gg_val = girth_G(adj, alive_ids)
            gh.append(gh_val); gg.append(gg_val); bs.append(B)
        ghs = [x for x in gh if x >= 0]
        frac2 = float(np.mean(np.array(ghs) == 2))
        res[str(n)] = {"girth_H_min": int(min(ghs)), "girth_H_max": int(max(ghs)),
                       "frac_girth2": frac2, "B_mean": float(np.mean(bs))}
        print(f"n={n}: girth_H min={min(ghs)} max={max(ghs)} frac=2:{frac2:.2f} "
              f"girth_G min={min([x for x in gg if x>=0])} |B|={np.mean(bs):.1f}", flush=True)
    p = out_path("finiten", "skeleton_girth_large.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
