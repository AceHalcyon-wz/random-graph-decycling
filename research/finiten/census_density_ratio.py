# -*- coding: utf-8 -*-
"""R622: 分支 A/B 密度比 f_B(δ)/f_A(δ) 在 δ→0.5^- 的正下界 —— sup p_A<1 的核心量。

p_A(δ)=P(S<=1|δ'=δ)=f_A/(f_A+f_B)。sup p_A<1 ⟺ f_B/f_A 有正下界于 δ<0.5。
本脚本: clip 后分别测分支 A(S<=1) 与分支 B(S>1) 的 δ' 密度, 看 δ→0.5^- 处比值。
用法: python research/finiten/census_density_ratio.py [c] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    N = int(sys.argv[2]) if len(sys.argv) > 2 else (1 << 18)
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)

    dA = []; dB = []
    for _ in range(150):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        S = seg_sum(dp, K, starts, N)
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        maskA = (S <= 1.0) & (dnew < 0.5)
        maskB = (S > 1.0) & (dnew < 0.5)
        dA.append(dnew[maskA]); dB.append(dnew[maskB])
    dA = np.concatenate(dA); dB = np.concatenate(dB)

    # 密度比: 在 δ∈[0.45,0.5) 上, f_B/f_A
    bins = np.linspace(0.0, 0.5, 51)
    hA, _ = np.histogram(dA, bins=bins)
    hB, _ = np.histogram(dB, bins=bins)
    centers = 0.5 * (bins[:-1] + bins[1:])
    print("δ 区间 [0.45,0.5) 的密度比 f_B/f_A:")
    ratio = np.where(hA > 0, hB / np.maximum(hA, 1), 0.0)
    for i in range(len(centers)):
        if centers[i] >= 0.44:
            print(f"  δ∈[{bins[i]:.2f},{bins[i+1]:.2f}): f_A={hA[i]} f_B={hB[i]} ratio={ratio[i]:.3f}")
    # 下界
    mask = (centers >= 0.45) & (centers < 0.5)
    lb = ratio[mask].min() if mask.sum() else 0.0
    print(f"\nδ→0.5^- 的 f_B/f_A 最小比值 = {lb:.3f} (正下界 ⟹ sup p_A<1)")
    print(f"对应 p_A 上界 = {1/(1+lb):.3f}")

    p = out_path("finiten", "census_density_ratio.json")
    with open(p, "w") as f:
        json.dump({"c": c, "N": N, "ratio_lb": float(lb), "pA_ub": float(1/(1+lb))}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
