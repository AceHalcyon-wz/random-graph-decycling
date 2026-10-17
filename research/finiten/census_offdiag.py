# -*- coding: utf-8 -*-
"""R675: T~ 的负区<->正区耦合方向 —— 孤立本征值 0.906 的来源(单向 vs 双向耦合)。

C1 口径 δ_k<0 的 J=0 ⟹ T_正负(正区<-负区)=0? 若单向耦合, T~ 上三角, ρ=sup p_A=0.88.
但实际 0.906>0.88, 说明有非零的负区->正区耦合(δ=0 边界? D=0 的 argmax?)。
本脚本测 T_负正 与 T_正负 的谱范数, 定位耦合方向。
用法: python research/finiten/census_offdiag.py [c] [M] [N]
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
    mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
    neg = mid < 0.0
    pos = mid > 0.0
    # T_负正 = 负区输出(行) <- 正区输入(列)
    T_np = T[np.ix_(neg, pos)]
    # T_正负 = 正区输出(行) <- 负区输入(列)
    T_pn = T[np.ix_(pos, neg)]
    snp = np.linalg.svd(T_np, compute_uv=False)[0]
    spn = np.linalg.svd(T_pn, compute_uv=False)[0]
    print(f"T_负正(负区<-正区) 谱范数 σ1={snp:.4f}")
    print(f"T_正负(正区<-负区) 谱范数 σ1={spn:.4f}")
    print(f"(T_正负=0 ⟹ 上三角 ⟹ ρ=sup p_A=0.88; T_正负>0 ⟹ 双向耦合 ⟹ 孤立点 0.906)")
    # 对角(正区) sup p_A
    diag = np.diag(T)
    print(f"正区对角 max = {diag[pos].max():.4f}")
    p = out_path("finiten", "census_offdiag.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"T_np_s1": float(snp), "T_pn_s1": float(spn)}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()


def main2():
    # 测 T_正正 的谱(正区对角+正区非对角)
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    T, edge_vals = build_T(rng, c, M, N, 120)
    mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
    pos = mid > 0.0
    Tpp = T[np.ix_(pos, pos)]
    rho_pp = max(abs(z) for z in np.linalg.eigvals(Tpp))
    rho_T = max(abs(z) for z in np.linalg.eigvals(T))
    print(f"ρ(T_正正)={rho_pp:.4f} vs ρ(T~)={rho_T:.4f} (孤立点=正区内部?)")


if __name__ == "__main__" and False:
    main2()
