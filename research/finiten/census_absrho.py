# -*- coding: utf-8 -*-
"""R576 census 算子符号相消的严格度量：ρ(T~) vs ρ(T~_abs)。

关键结构（R560）：T~g = w_A·g − w_B·Lg，Lg(x)=E[Σ_{k≠argmax,δ_k>0} g(δ_k)|δ'=x,S>1]（正算子）。
T~_abs := 核为 E[Σ_k |J_k| 1[δ_k∈box]] 的非负算子（entrywise 逐点绝对值上界，T~ ≤ |T~| ≤ T~_abs）。
因 |T~^n| ≤ T~_abs^n（逐点），ρ(T~) ≤ ρ(T~_abs)。
T~_abs 是非负矩阵 ⟹ 谱半径 = PF 半径，且 Collatz–Wielandt:
    min_i 行和_i ≤ ρ(T~_abs) ≤ max_i 行和_i。
而行和_i = E[Σ_k|J_k| | δ'∈box_i] = E[1[S≤1] + 1[S>1](K⁺−1) | box_i] ≥ 1（S>1 ⟹ K⁺≥2 ⟹ K⁺−1≥1）。
⟹ ρ(T~_abs) ≥ 1 **严格**（非负矩阵行和处处≥1 ⟹ PF 半径≥1）。

结论（R576 定理）：**任何 entrywise 非负上界（Perron–Frobenius / Birkhoff / 单调 / Dobrushin / sup-范）都不可能证明 ρ(T~)<1**——因为其上界 ρ(T~_abs)≥1。符号相消（分支 B 纯负和）是使 ρ(T~)=0.9x<1 的**本质且不可绕过**的机制。
本脚本量化"相消增益" ρ(T~_abs) − ρ(T~)，并输出 T~_abs 的行和 min/max 以佐证下界 ≥1。
用法: python research/finiten/census_absrho.py [c] [M] [N] [iters]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_matrix(rng, c, M, N, iters, absflag):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])

    T = np.zeros((M, M))
    cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        if absflag:
            J = np.abs(J)
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K)
        boxchild = box_of[flat]
        np.add.at(T, (bout_rep, boxchild), J)
        np.add.at(cnt, bout, 1.0)
    T = T / np.maximum(cnt[:, None], 1.0)
    return T


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 120

    rng = np.random.default_rng(0)
    T = build_matrix(rng, c, M, N, iters, absflag=False)
    rng = np.random.default_rng(0)
    Tabs = build_matrix(rng, c, M, N, iters, absflag=True)

    ev_signed = sorted(np.linalg.eigvals(T), key=lambda z: abs(z), reverse=True)
    ev_abs = sorted(np.linalg.eigvals(Tabs), key=lambda z: abs(z), reverse=True)
    rho_signed = max(abs(z) for z in ev_signed)
    rho_abs = max(abs(z) for z in ev_abs)

    rowsum = Tabs.sum(axis=1)
    print(f"c={c} M={M} N={N} iters={iters}:")
    print(f"  rho(T~)      = {rho_signed:.4f}")
    print(f"  rho(T~_abs)  = {rho_abs:.4f}")
    print(f"  相消增益      = {rho_abs - rho_signed:.4f}")
    print(f"  T~_abs 行和 min/max = {rowsum.min():.4f} / {rowsum.max():.4f}  (理论下界 ≥1)")
    print(f"  top |eig| signed: {[f'{abs(z):.4f}' for z in ev_signed[:5]]}")
    print(f"  top |eig| abs   : {[f'{abs(z):.4f}' for z in ev_abs[:5]]}")
    res = {"c": c, "M": M, "N": N, "iters": iters,
           "rho_signed": float(rho_signed), "rho_abs": float(rho_abs),
           "cancel_gain": float(rho_abs - rho_signed),
           "rowsum_min": float(rowsum.min()), "rowsum_max": float(rowsum.max()),
           "top_signed": [complex(z).real for z in ev_signed[:5]],
           "top_abs": [complex(z).real for z in ev_abs[:5]]}
    p = out_path("finiten", "census_absrho.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
