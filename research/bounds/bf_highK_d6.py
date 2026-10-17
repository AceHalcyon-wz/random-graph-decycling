# -*- coding: utf-8 -*-
"""R639: d=6 森林一阶矩阈值 1-α₁ 的高 K 外推（补 R433 缺口）。"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.bounds.forest_vs_pf_threshold import alpha1, fit_inf


def main():
    d = 6
    Ks = (400, 600, 900, 1200, 1800)
    vals = []
    for K in Ks:
        a, _ = alpha1(d, K, True)
        vals.append(float(a))
        print(f"d=6 K={K}: alpha1={a:.6f} -> 1-alpha1={1-a:.6f} "
              f"(θ_RS(6)=0.42360, 旧 1-α₁=0.42264)", flush=True)
    fit = fit_inf(Ks, vals)
    a_inf_A = float(fit["modelA"])
    a_inf_B = float(fit["modelB"])
    print(f"\n外推 1-α₁(∞;6) 模型A = {1-a_inf_A:.6f}  模型B = {1-a_inf_B:.6f}")
    print(f"  θ_RS(6)=0.42360  Δ_A={0.42360-(1-a_inf_A):.2e}  Δ_B={0.42360-(1-a_inf_B):.2e}")
    print(f"  残差 residA={fit['residA']:.2e} residB={fit['residB']:.2e}")
    p = out_path("firstmoment", "bf_highK_d6.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"d": d, "Ks": list(Ks), "alpha1": vals,
                   "one_minus_A": float(1-a_inf_A), "one_minus_B": float(1-a_inf_B)}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
