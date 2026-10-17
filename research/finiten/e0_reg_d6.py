# -*- coding: utf-8 -*-
"""R628: d=6 正则图 E₀ 精确测量（swap 采样，补 R414 缺口）。"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from decycling.graphthy.graphs import sample_regular_edges_swap
from research.finiten.pf_relax_gap import ilp_pf_decycling


def main():
    d = 6
    res = []
    for n in (40, 60, 80, 100):
        for seed in range(4):
            rng = np.random.default_rng(seed)
            lo, hi = sample_regular_edges_swap(n, d, rng)
            edges = [(int(a), int(b)) for a, b in zip(lo, hi)]
            e0 = ilp_pf_decycling(n, edges, time_limit=90.0)
            res.append({"d": d, "n": n, "seed": seed, "E0": e0, "E0_over_n": e0 / n})
            print(f"d={d} n={n} seed={seed}: E0={e0} E0/n={e0/n:.4f} "
                  f"(θ_RS(6)=0.42360, 一阶矩 1-α₁=0.42264)", flush=True)
    p = out_path("finiten", "e0_reg_d6.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
