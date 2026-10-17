# -*- coding: utf-8 -*-
"""R668: M-矩阵判据 —— ρ(T~)<1 ⟺ I-T~ 是 M-矩阵(非奇异)。

T~ 是 Z-矩阵(非对角<=0) ⟹ I-T~ 也是 Z-矩阵。M-矩阵判据(符号感知, 非 |T~| 谱):
① 逆非负; ② 主子式全正; ③ 存在正向量 v 使 (I-T~)v>0(逐点); ④ 对角占优。
本脚本测 ③(强正向量)与对角占优, 看是否给出 ρ<1 的符号感知判据。
用法: python research/finiten/census_mmatrix.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_T(rng, c, M, N, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    T = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        np.add.at(T, (bout_rep, boxchild), J)
        np.add.at(cnt, bout, 1.0)
    T = T / np.maximum(cnt[:, None], 1.0)
    return T


def main():
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    T = build_T(rng, c, M, N, 120)
    IminusT = np.eye(M) - T
    # ① 逆非负
    inv = np.linalg.inv(IminusT)
    frac_neg_inv = float((inv < -1e-8).mean())
    print(f"① (I-T~)^{-1} 负条目占比 = {frac_neg_inv:.4f} (0 ⟹ M-矩阵/逆非负)")

    # ② 强正向量: 找 v>0 使 (I-T~)v > 0 逐点
    # 用常数向量 v=1: (I-T~)1 = 1 - T~1 = 1 - (p_A - TBabs·1)
    v1 = np.ones(M)
    Iv = IminusT @ v1
    print(f"③ (I-T~)1 的 min = {Iv.min():.4f} (>0 逐点 ⟹ M-矩阵)")
    frac_pos_Iv = float((Iv > 0).mean())
    print(f"   (I-T~)1 > 0 的占比 = {frac_pos_Iv:.4f}")

    # ③ 对角占优
    diag = np.diag(IminusT)
    offsum = np.abs(IminusT - np.diag(diag)).sum(axis=1)
    frac_dd = float((diag > offsum).mean())
    print(f"③ 严格对角占优占比 = {frac_dd:.4f}")

    rho = max(abs(z) for z in np.linalg.eigvals(T))
    print(f"\nρ(T~)={rho:.4f}")
    p = out_path("finiten", "census_mmatrix.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"frac_neg_inv": frac_neg_inv, "min_Iv": float(Iv.min()),
                   "frac_pos_Iv": frac_pos_Iv, "frac_dd": frac_dd,
                   "rho": float(rho)}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
