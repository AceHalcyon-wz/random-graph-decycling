# -*- coding: utf-8 -*-
"""R657: T~ 的 Z-矩阵结构（非对角 <=0）与谱界 —— 符号相消的一个新角度。

T~ = M_{p_A} - TBabs, 对角 = p_A>=0, 非对角 = -TBabs <=0 ⟹ Z-矩阵。
Z-矩阵谱理论: 行和(含符号)与谱半径的关系; 若 T~ 是 M-矩阵型, ρ 有界。
本脚本测: ①T~ 非对角符号(确认 Z-矩阵); ②行和(净增长)分布; ③谱半径 vs 行和上界。
用法: python research/finiten/census_zmatrix.py [c] [M] [N]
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
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    T, edge_vals = build_T(rng, c, M, N, 120)

    # ① 非对角符号
    off = T - np.diag(np.diag(T))
    frac_neg_off = float((off < -1e-10).mean())
    frac_pos_off = float((off > 1e-10).mean())
    print(f"=== Z-矩阵结构 ===")
    print(f"  非对角负占比 = {frac_neg_off:.3f}, 正占比 = {frac_pos_off:.3f} (Z-矩阵需正=0)")
    diag = np.diag(T)
    print(f"  对角 p_A: min={diag.min():.4f} max={diag.max():.4f} 负对角占比={float((diag<0).mean()):.3f}")

    # ② 行和(净增长)
    rowsum = T.sum(axis=1)
    print(f"\n=== 行和(净增长 E[ΣJ|δ']) ===")
    print(f"  min={rowsum.min():.4f} max={rowsum.max():.4f} mean={rowsum.mean():.4f}")

    # ③ 谱半径 vs 行和
    rho = max(abs(z) for z in np.linalg.eigvals(T))
    print(f"\n=== 谱半径 ===")
    print(f"  ρ(T~)={rho:.4f}  行和 max={rowsum.max():.4f}")
    print(f"  (若行和 max<1 且 T~ 是某正条件, 可能给 ρ<1)")

    # ④ 行和 max <1 ? 逐点
    frac_rowsum_lt1 = float((rowsum < 1).mean())
    print(f"  行和 <1 的占比 = {frac_rowsum_lt1:.3f} (全 <1 ⟹ 若正算子则 ρ<1)")

    p = out_path("finiten", "census_zmatrix.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"frac_neg_off": frac_neg_off, "frac_pos_off": frac_pos_off,
                   "rho": float(rho), "rowsum_max": float(rowsum.max()),
                   "frac_rowsum_lt1": frac_rowsum_lt1}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
