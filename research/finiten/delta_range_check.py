# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step


def main():
    c = 3.0
    for seed in (0, 1, 2):
        for N in (1 << 16, 1 << 18):
            rng = np.random.default_rng(seed)
            d = rng.uniform(-1.0, 1.0, N)
            for t in range(300):
                flat, starts, K = draw_inputs(rng, N, c)
                d = delta_step(d, flat, starts, K, N)
            exact_half = float(np.mean(np.abs(d - 0.5) < 1e-12))
            above_half = float(np.mean(d > 0.5))
            near = float(np.mean(np.abs(d - 0.5) < 1e-6))
            print(f"seed={seed} N={N}: min={d.min():+.5f} max={d.max():+.5f} "
                  f"精确0.5={exact_half:.5f} δ>0.5={above_half:.5f} |δ-0.5|<1e-6={near:.5f}")


if __name__ == "__main__":
    main()
