# -*- coding: utf-8 -*-
"""R669: 对称化 S=D^{-1/2} N D^{-1/2} —— ρ(T~)=max|1-λ_i(S)|, 符号相消化为对称谱。

T~ = D - N (D=diag(p_A), N=TBabs 非负)。若 D 可逆(限制 p_A>0), T~ 相似于 I-S,
S = D^{-1/2} N D^{-1/2} 对称 ⟹ ρ(T~) = max_i |1 - λ_i(S)|。
ρ(T~)<1 ⟺ λ_i(S) ∈ (0,2) ⟺ S 正定 且 ρ(S)<2。
本脚本测 S 的谱(λ_min/λ_max), 验证 ρ(T~)=max|1-λ|, 定位符号相消的对称形式。
用法: python research/finiten/census_symm.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_blocks(rng, c, M, N, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    TA = np.zeros((M, M)); TBneg = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        pos = J > 0; neg = J < 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(TBneg, (bout_rep[neg], boxchild[neg]), J[neg])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    Nmat = -TBneg / np.maximum(cnt[:, None], 1.0)  # TBabs
    return TA, Nmat


def main():
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    TA, Nmat = build_blocks(rng, c, M, N, 120)
    T = TA - Nmat  # T~ = TA - TBabs
    D = np.diag(T)  # D' = diag(T~) = p_A - N_diag (正确口径)
    # 限制 D > 0 的子矩阵
    pos = D > 1e-6
    Dp = D[pos]
    Np = -T[np.ix_(pos, pos)]  # 非对角部分(取 T~ 的非对角绝对值)
    np.fill_diagonal(Np, 0.0)  # 去掉对角
    S = Np / np.sqrt(Dp[:, None] * Dp[None, :])  # S[i,j] = N[i,j]/sqrt(D[i]D[j])
    print(f"S 对称度: max|S-S^T|={np.max(np.abs(S-S.T)):.6f}")
    evS = np.linalg.eigvalsh((S + S.T) / 2)  # 对称化 S
    print(f"S 谱(对称化): λ_min={evS[0]:.4f} λ_max={evS[-1]:.4f}")
    print(f"ρ(T~) 预测 = max|1-λ_i(S)| = {max(abs(1-evS[0]), abs(1-evS[-1])):.4f}")
    rhoT = max(abs(z) for z in np.linalg.eigvals(T))
    print(f"ρ(T~) 实际 = {rhoT:.4f}")
    print(f"λ_min>0 且 λ_max<2? {'是' if evS[0] > 0 and evS[-1] < 2 else '否'}")
    p = out_path("finiten", "census_symm.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"lam_min": float(evS[0]), "lam_max": float(evS[-1]),
                   "rho_pred": float(max(abs(1-evS[0]), abs(1-evS[-1]))),
                   "rhoT": float(rhoT)}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
