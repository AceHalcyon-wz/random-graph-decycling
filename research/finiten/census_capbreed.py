# -*- coding: utf-8 -*-
"""R631: 单正子繁殖率 R_c(1/2) 的 c 依赖（向量化）—— 天花板坍缩严格化的核心量。

R_c(1/2)=c·P(S_other<=1/2), S_other=S-D=其余子正部之和。
用法: python research/finiten/census_capbreed.py
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum


def main():
    N = 1 << 18
    res = {}
    for c in (2.0, 3.0, 4.0, 4.5, 5.0, 6.0):
        rng = np.random.default_rng(0)
        d = rng.uniform(-1.0, 1.0, N)
        for _ in range(400):
            flat, starts, K = draw_inputs(rng, N, c)
            d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        S_other_le = []
        for _ in range(80):
            flat, starts, K = draw_inputs(rng, N, c)
            dp = np.maximum(d[flat], 0.0)
            D = seg_max(dp, K, starts, N)
            S = seg_sum(dp, K, starts, N)
            nz = K > 0
            S_other = S[nz] - D[nz]
            S_other_le.append((S_other <= 0.5).mean())
        P = float(np.mean(S_other_le))
        R = c * P
        res[str(c)] = {"P": P, "R_c": R}
        print(f"c={c}: P(S_other<=1/2)={P:.4f}  R_c(1/2)={R:.4f}  (c_ceiling≈4.2)")
    p = out_path("finiten", "census_capbreed.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
