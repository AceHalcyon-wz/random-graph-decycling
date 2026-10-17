# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step


def main():
    c = 3.0
    N = 1 << 18
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for t in range(400):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    # 精确统计
    exact_half = np.mean(np.abs(d - 0.5) < 1e-12)
    near_half = np.mean(np.abs(d - 0.5) < 1e-6)
    in_band = np.mean((d > 0.49) & (d <= 0.5))
    # 帽区内的精确值分布
    cap = d[d > 0.49]
    uniq = np.unique(np.round(cap, 6))
    print(f"δ 恰好=0.5 (1e-12): {exact_half:.5f}")
    print(f"δ 接近0.5 (1e-6): {near_half:.5f}")
    print(f"δ∈(0.49,0.5]: {in_band:.5f}")
    print(f"帽区(>0.49) 唯一值数: {len(uniq)}, 前10个精确值: {uniq[-10:]}")
    # 是否都是精确 0.5
    print(f"帽区中精确=0.5 的比例: {np.mean(np.abs(cap - 0.5) < 1e-12):.5f}")
    print(f"帽区中 <0.5 的比例: {np.mean(cap < 0.5):.5f}")


if __name__ == "__main__":
    main()
