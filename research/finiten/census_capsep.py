# -*- coding: utf-8 -*-
"""R617e: 帽原子精确分离后的 T~ 谱 —— 裁决 ρ(T~)=1(帽点态不动点) vs 0.91(伪影)。

理论: (T~ g)(0.5)=g(0.5) 点态恒等(δ'=0.5 强制 δ_argmax=0.5) ⟹ 若 μ 在 0.5 有正 delta 质量,
则帽原子是 T~ 的孤立不动点, ρ(T~)=1。数值 0.91 疑为"帽 delta 与连续带混 box"的伪影。
本脚本把 δ=0.5 精确(|δ-0.5|<1e-12)的粒子单独放一个 box, 其余等质量分箱, 测 T~ 谱。
用法: python research/finiten/census_capsep.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
from research.finiten.census_j_convention import census_j


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c); d = delta_step(d, flat, starts, K, N)

    # 帽原子精确分离: box 0 = 精确 δ=0.5; 其余等质量 M-1 箱
    is_cap = np.abs(d - 0.5) < 1e-12
    n_cap = int(is_cap.sum())
    print(f"帽原子(精确0.5)数 = {n_cap} ({n_cap/N:.5f})")
    n_cont = N - n_cap
    box_of = np.empty(N, dtype=np.int64)
    # 连续部分排序等质量分箱到 1..M-1
    cont_idx = np.where(~is_cap)[0]
    d_cont = d[cont_idx]
    order_c = np.argsort(d_cont, kind='stable')
    rank = np.empty(n_cont, dtype=np.int64)
    rank[order_c] = np.arange(n_cont) * (M - 1) // max(n_cont, 1)
    box_of[cont_idx] = 1 + np.minimum(rank, M - 2)
    box_of[is_cap] = 0  # 帽 box
    # edge_vals: box 边界值（用于 bout 映射）
    # 帽 box=0 对应 δ=0.5; 连续 box 用分位数
    edges_c = np.linspace(0, n_cont, M).astype(np.int64)  # M 个边界 → M-1 连续箱
    # 连续 box b(1..M-1) 的 δ 边界
    d_cont_sorted = d_cont[order_c]
    edge_vals_cont = np.array([d_cont_sorted[min(edges_c[b], n_cont - 1)] for b in range(M)])
    # 完整 edge_vals: 帽 box 用 [0.5, 0.5+eps]
    edge_vals = np.empty(M + 1)
    edge_vals[0] = 0.5
    edge_vals[1] = 0.5
    edge_vals[2:] = edge_vals_cont[1:]  # 连续部分边界

    T = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(80):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        # bout: 帽原子(精确0.5) → box 0; 否则 searchsorted 连续边界
        bout = np.empty(N, dtype=np.int64)
        is_cap_new = np.abs(dnew - 0.5) < 1e-12
        bout[is_cap_new] = 0
        bout[~is_cap_new] = 1 + np.clip(
            np.searchsorted(edge_vals_cont[1:], dnew[~is_cap_new], side='right') - 1, 0, M - 2)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        np.add.at(T, (bout_rep, boxchild), J)
        np.add.at(cnt, bout, 1.0)
    T = T / np.maximum(cnt[:, None], 1.0)
    # 帽 box 行和（=P(分支A | δ'=0.5 精确)）
    cap_rowsum = T[0].sum()
    print(f"帽 box 行和 = {cap_rowsum:.6f}  (理论点态不动点应=1)")
    ev = sorted(np.linalg.eigvals(T), key=lambda z: abs(z), reverse=True)
    print(f"ρ(T~ 帽分离) = {max(abs(z) for z in ev):.5f}")
    print(f"top |eig|: {[f'{abs(z):.4f}' for z in ev[:8]]}")
    res = {"c": c, "M": M, "N": N, "n_cap": n_cap, "cap_rowsum": float(cap_rowsum),
           "rho": max(abs(z) for z in ev), "top_evals": [complex(z).real for z in ev[:8]]}
    p = out_path("finiten", "census_capsep.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
