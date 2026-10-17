# -*- coding: utf-8 -*-
"""R667: T~ 全实谱 + 可对称化(细致平衡)验证 —— 符号相消的隐藏对称性。

R666: T~ 全实谱(虚部≈0)。若 T~ 可对称化(D^{1/2}T~D^{-1/2} 对称), 则 ρ(T~)=ρ(对称),
可用对称矩阵谱理论(Rayleigh/Courant-Fischer)界——可能绕过符号相消。
本脚本测: ①细致平衡 T~[i,j]π_j = T~[j,i]π_i; ②对称化后的谱 vs ρ(T~)。
用法: python research/finiten/census_symmetrizable.py [c] [M] [N]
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
    return T, cnt


def main():
    c = 3.0; M = 300; N = 1 << 16
    rng = np.random.default_rng(0)
    print("building ...")
    T, cnt = build_T(rng, c, M, N, 120)
    # ① 全实谱确认
    ev = np.linalg.eigvals(T)
    print(f"全实谱: max|Im|={np.abs(ev.imag).max():.5f}")

    # ② 细致平衡: 用平稳测度 π 作为权重, 测 T[i,j]π_j vs T[j,i]π_i
    pi = cnt / cnt.sum()
    # 只测 pi>0 的子矩阵(避免除 0)
    pos = pi > 1e-12
    Tp = T[np.ix_(pos, pos)]
    pip = pi[pos]
    S = Tp * np.sqrt(pip[None, :] / pip[:, None])
    asym = float(np.max(np.abs(S - S.T)))
    print(f"对称化 S = T·√(π_j/π_i) 的非对称度 = {asym:.5f} (0 ⟹ 可对称化/细致平衡)")
    # ③ S 的谱 vs ρ(T)
    evS = np.linalg.eigvals(S)
    rhoS = max(abs(z) for z in evS)
    rhoT = max(abs(z) for z in ev)
    print(f"ρ(S 对称化)={rhoS:.4f} vs ρ(T~)={rhoT:.4f}")
    print(f"S 是否对称: {asym < 1e-3}")
    p = out_path("finiten", "census_symmetrizable.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"max_im": float(np.abs(ev.imag).max()), "asym": float(asym),
                   "rhoS": float(rhoS), "rhoT": float(rhoT)}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
