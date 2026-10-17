# -*- coding: utf-8 -*-
"""R661: 两态模型验证 —— 孤立本征值 = (p̄+√(p̄²+4m̄n̄))/2, λ<1 ⟺ m̄n̄<1-p̄。

两态(负区/正区)耦合矩阵 [[0,-m̄],[-n̄,p̄]], 本征值 λ=(p̄±√(p̄²+4m̄n̄))/2。
孤立本征值(>p̄) = (p̄+√(p̄²+4m̄n̄))/2。测 p̄/m̄/n̄ 验证 λ≈0.906。
用法: python research/finiten/census_twostate.py [c] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum


def main():
    c = 3.0
    N = 1 << 18
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(400):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)

    # 测 p̄(正区平均 p_A)、m̄(负区 E[K⁺-1|N>1])、n̄(正区到负区耦合)
    pA_vals = []; mbar_vals = []; nbar_vals = []
    for _ in range(100):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        D = seg_max(dp, K, starts, N)
        S = seg_sum(dp, K, starts, N)
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        # p_A = P(S<=1 | δ') 用 S<=1 指示, 按 δ' 正负分组
        sle1 = (S <= 1.0).astype(float)
        pos_out = dnew > 0
        neg_out = dnew < 0
        # p̄ = 正区输出的 P(S<=1)
        if pos_out.sum():
            pA_vals.append(sle1[pos_out].mean())
        # m̄ = 负区输出的 K⁺-1 (非max正子数)
        nz = neg_out & (K > 0)
        if nz.sum():
            # K⁺ = 正子数
            pos_cnt = np.zeros(N)
            for i in np.flatnonzero(nz):
                s, e = starts[i], starts[i] + K[i]
                pos_cnt[i] = (dp[s:e] > 0).sum()
            mbar_vals.append((pos_cnt[nz] - 1).mean())
        # n̄ = 正区输出的 TBabs 质量(非max正子数)
        if pos_out.sum():
            pos_cnt2 = np.zeros(N)
            for i in np.flatnonzero(pos_out & (K > 0)):
                s, e = starts[i], starts[i] + K[i]
                pos_cnt2[i] = (dp[s:e] > 0).sum()
            nbar_vals.append((pos_cnt2[pos_out & (K > 0)] - 1).mean())

    pbar = float(np.mean(pA_vals))
    mbar = float(np.mean(mbar_vals))
    nbar = float(np.mean(nbar_vals))
    lam = (pbar + np.sqrt(pbar ** 2 + 4 * mbar * nbar)) / 2
    print(f"p̄={pbar:.4f}  m̄=E[K⁺-1|负区]={mbar:.4f}  n̄={nbar:.4f}")
    print(f"两态模型 λ = (p̄+√(p̄²+4m̄n̄))/2 = {lam:.4f}  (对照 ρ(T̃)=0.906)")
    print(f"λ<1 ⟺ m̄n̄<1-p̄: m̄n̄={mbar*nbar:.4f} vs 1-p̄={1-pbar:.4f}")
    p = out_path("finiten", "census_twostate.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"pbar": pbar, "mbar": mbar, "nbar": nbar, "lam": float(lam)}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
