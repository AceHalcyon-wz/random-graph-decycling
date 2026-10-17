# -*- coding: utf-8 -*-
"""R633: Yarovaya 符号感知谱定理的适用性验证 —— B=-TBabs 的正/负本征值。

Yarovaya(TPA 2025): A+B 超过 A 谱上界的本征值数 <= B 的正本征值数(A 非自伴, B 有限维)。
应用: A=M_{p_A}(乘法算子, 谱[0,sup p_A]), B=-TBabs。验证:
① T~ 超过 sup p_A 的本征值数(应=1, R625) vs B 的正本征值数;
② B 的正本征值的大小(是否 < 1-sup p_A=0.12, 这决定 ρ<1)。
用法: python research/finiten/census_yarovaya.py [c] [M] [N]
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
    return TA, TBabs


def main():
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    TA, TBabs = build_blocks(rng, c, M, N, 120)
    sup_pA = float(np.diag(TA).max())
    B = -TBabs  # A+B = TA - TBabs = T~

    evB = np.linalg.eigvals(B)
    posB = np.sort(np.real(evB)[np.real(evB) > 1e-8])[::-1]
    negB = np.sort(np.real(evB)[np.real(evB) < -1e-8])
    print(f"=== B=-TBabs 的本征值 ===")
    print(f"  正本征值数 = {len(posB)}, 最大正 = {posB[0]:.4f}" + (f", 次大 = {posB[1]:.4f}" if len(posB) > 1 else ""))
    print(f"  负本征值数 = {len(negB)}, 最小负 = {negB[0]:.4f}" if len(negB) else "  负本征值数 = 0")

    T = TA - TBabs
    evT = np.linalg.eigvals(T)
    above = [abs(z) for z in evT if abs(z) > sup_pA + 0.01]
    print(f"\n=== Yarovaya 印证 ===")
    print(f"  sup p_A = {sup_pA:.4f}")
    print(f"  T~ 超过 sup p_A 的本征值数 = {len(above)} (值: {[f'{a:.3f}' for a in above]})")
    print(f"  B 的正本征值数 = {len(posB)}  (定理: 超界数 <= 正数)")
    print(f"  B 的最大正本征值 = {posB[0]:.4f}  (若 < 1-sup p_A={1-sup_pA:.3f} 则可能给 ρ<1)")

    res = {"c": c, "sup_pA": sup_pA, "n_posB": len(posB), "max_posB": float(posB[0]) if len(posB) else 0.0,
           "n_negB": len(negB), "n_above": len(above), "above_vals": above}
    p = out_path("finiten", "census_yarovaya.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
