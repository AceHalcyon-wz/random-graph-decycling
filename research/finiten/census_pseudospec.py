# -*- coding: utf-8 -*-
"""R671: T~ 的 ε-伪谱半径 —— 符号相消的数值稳定性(ρ=0.906 对扰动稳健性)。

伪谱 Λ_ε = {z: σ_min(zI-T~) < ε}。ε-伪谱半径 ρ_ε = sup{|z|: z∈Λ_ε}。
若 ρ_ε < 1 对中等 ε, 则 ρ<1 数值稳定; 若 ρ_ε 快速 >1, 则非正常性使谱对扰动敏感。
用法: python research/finiten/census_pseudospec.py [c] [M] [N]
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
    c = 3.0; M = 200; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    T = build_T(rng, c, M, N, 120)
    # 伪谱: 在复平面网格上测 σ_min(zI - T)
    xs = np.linspace(-0.5, 1.6, 60)
    ys = np.linspace(-0.5, 0.5, 30)
    res = {}
    for eps in (1e-1, 1e-2, 1e-3):
        maxz = 0.0
        for y in ys:
            for x in xs:
                z = complex(x, y)
                smin = np.linalg.svd(z * np.eye(M) - T, compute_uv=False)[-1]
                if smin < eps:
                    maxz = max(maxz, abs(z))
        res[str(eps)] = maxz
        print(f"ε={eps:.0e}: 伪谱半径 ρ_ε={maxz:.3f}")
    rho = max(abs(z) for z in np.linalg.eigvals(T))
    print(f"真谱半径 ρ(T~)={rho:.4f}")
    p = out_path("finiten", "census_pseudospec.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"rho": float(rho), **{k: v for k, v in res.items()}}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
