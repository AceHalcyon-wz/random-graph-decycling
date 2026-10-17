# -*- coding: utf-8 -*-
"""R625: TBabs 相对 M_{p_A} 的紧性验证 —— TBabs(M_{p_A}-zI)^{-1} 奇异值衰减。

Weyl 定理(相对紧版本): 若 TBabs 是 M_{p_A}-紧的(即 TBabs(M_{p_A}-zI)^{-1} 紧, z∉σ(M_{p_A})),
则 σ_ess(T~)=σ_ess(M_{p_A})=[0,sup p_A]。若 sup p_A<1 且离散谱<1, 则 ρ(T~)<1。
本脚本测 TBabs(TA-1.1I)^{-1} 的奇异值衰减(1.1 在 [0,0.88] 外)。
用法: python research/finiten/census_relcompact.py [c] [M] [N]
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
    TBabs = -TBneg / np.maximum(cnt[:, None], 1.0)
    return TA, TBabs, edge_vals


def main():
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    TA, TBabs, edge_vals = build_blocks(rng, c, M, N, 120)

    # 相对紧性: TBabs (TA - zI)^{-1} 的奇异值
    z = 1.1
    Rz = np.linalg.inv(TA - z * np.eye(M))
    rel = TBabs @ Rz
    s_rel = np.linalg.svd(rel, compute_uv=False)
    s_tb = np.linalg.svd(TBabs, compute_uv=False)
    print(f"=== 相对紧性 (z={z}) ===")
    print(f"TBabs 奇异值: σ1={s_tb[0]:.4f} σ2={s_tb[1]:.4f} σ50={s_tb[49]:.4f} σ100={s_tb[99]:.4f} σ200={s_tb[199]:.4f}")
    print(f"TBabs(TA-zI)^-1 奇异值: σ1={s_rel[0]:.4f} σ2={s_rel[1]:.4f} σ5={s_rel[4]:.4f} σ50={s_rel[49]:.4f} σ100={s_rel[99]:.4f} σ200={s_rel[199]:.4f}")
    # 相对紧 ⟺ 奇异值快速衰减到 0
    print(f"  前10能量占比: rel={(s_rel[:10]**2).sum()/(s_rel**2).sum():.4f} vs tb={(s_tb[:10]**2).sum()/(s_tb**2).sum():.4f}")

    # Weyl 对照: σ_ess(T~) 应 = [0, sup p_A]
    sup_pA = float(np.diag(TA).max())
    T = TA - TBabs
    ev = np.sort(np.linalg.eigvals(T))[::-1]
    # 谱的"密集部分"（本质谱）vs "孤立部分"（离散谱）
    # 本质谱上界 = sup p_A; 离散谱 = 高于 sup_pA 的本征值
    discrete = [abs(z) for z in ev if abs(z) > sup_pA + 0.01]
    print(f"\n=== Weyl 对照 ===")
    print(f"  sup p_A = {sup_pA:.4f}")
    print(f"  ρ(T~) = {abs(ev[0]):.4f}")
    print(f"  高于 sup p_A 的离散本征值: {[f'{d:.3f}' for d in discrete]}")

    res = {"c": c, "z": z, "sup_pA": sup_pA, "rho_T": float(abs(ev[0])),
           "tb_s1": float(s_tb[0]), "rel_s1": float(s_rel[0]),
           "rel_s100": float(s_rel[99]), "discrete": discrete}
    p = out_path("finiten", "census_relcompact.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
