# -*- coding: utf-8 -*-
"""R701: ρ(D_pos-N_pos) 的 c 依赖 —— 正区内部符号相消的有效域 vs ρ(T~) 的 c≲7。

R675: ρ(T~)=ρ(D_pos-N_pos)。本脚本扫 c=3..8, 测正区内部符号相消的 c 依赖,
看穿越 1 是否与 ρ(T~) 的 c*≈7 一致。
用法: python research/finiten/census_pos_scan.py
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
    return T, edge_vals


def main():
    M = 250; N = 1 << 16
    res = {}
    for c in (3.0, 4.0, 5.0, 6.0, 7.0, 8.0):
        rng = np.random.default_rng(0)
        T, edge_vals = build_T(rng, c, M, N, 100)
        mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
        pos = mid > 0.0
        Tpp = T[np.ix_(pos, pos)]
        rho_pos = max(abs(z) for z in np.linalg.eigvals(Tpp))
        rho_T = max(abs(z) for z in np.linalg.eigvals(T))
        res[str(c)] = {"rho_pos": float(rho_pos), "rho_T": float(rho_T)}
        print(f"c={c}: ρ(D_pos-N_pos)={rho_pos:.4f}  ρ(T~)={rho_T:.4f}", flush=True)
    p = out_path("finiten", "census_pos_scan.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
