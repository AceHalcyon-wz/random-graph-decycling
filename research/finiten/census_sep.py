# -*- coding: utf-8 -*-
"""R617d: TA/TBabs 谱空间分离(主角度) + 乘积谱 —— 判断 rho(TA-TBabs)<1 是否可走"谱分离"。

R617c: rho(TA)=0.895(真亚临界, Perron 向量在帽)、rho(TBabs)=0.78(Perron 向量在非帽)。
若 TA 与 TBabs 的谱空间近似正交(主角度大), 则 rho(TA-TBabs) ≈ max(rho(TA),rho(TBabs)),
严格化可走: rho(TA)<1 ∧ rho(TBabs)<1 ∧ 谱分离 ⟹ rho(TA-TBabs)<1。
本脚本测: 前 K 本征向量的主子空间夹角 + rho(TA·TBabs)/rho(TBabs·TA)。
用法: python research/finiten/census_sep.py [c] [M] [N]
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
        flat, starts, K = draw_inputs(rng, N, c); d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    TA = np.zeros((M, M)); TBneg = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        pos = J > 0; neg = J < 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(TBneg, (bout_rep[neg], boxchild[neg]), J[neg])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    TBneg = TBneg / np.maximum(cnt[:, None], 1.0)
    return TA, -TBneg, edge_vals


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    rng = np.random.default_rng(0)
    print(f"building c={c} M={M} ...")
    TA, TBabs, edge_vals = build_blocks(rng, c, M, N, 120)

    # 乘积谱
    p_AB = max(abs(z) for z in np.linalg.eigvals(TA @ TBabs))
    p_BA = max(abs(z) for z in np.linalg.eigvals(TBabs @ TA))
    print(f"\nrho(TA·TBabs)={p_AB:.4f}  rho(TBabs·TA)={p_BA:.4f}  (对照 rho(TA)·rho(TBabs)={0.8945*0.7792:.4f})")

    # 谱空间主角度: 取 TA 前 K 本征向量, TBabs 前 K 本征向量, 算子空间夹角
    evA, evecA = np.linalg.eig(TA)
    evB, evecB = np.linalg.eig(TBabs)
    idxA = np.argsort(-np.abs(evA))[:20]
    idxB = np.argsort(-np.abs(evB))[:20]
    UA = np.real(evecA[:, idxA]); UB = np.real(evecB[:, idxB])
    # 正交化
    UA, _ = np.linalg.qr(UA); UB, _ = np.linalg.qr(UB)
    # 主角度: 奇异值 of UA^T UB (在正交基下)
    S = np.linalg.svd(UA.T @ UB, compute_uv=False)
    print(f"\n=== 前 20 本征向量主子空间夹角 ===")
    print(f"  主角度 cos 谱(前5): {[f'{s:.3f}' for s in S[:5]]}")
    print(f"  最大 cos(最小夹角)={S[0]:.4f}  最小 cos(最大夹角)={S[-1]:.4f}")
    print(f"  (cos≈1 ⟹ 平行/重叠; cos≈0 ⟹ 正交/分离)")

    res = {"c": c, "M": M, "N": N,
           "rho_TA_TBabs": p_AB, "rho_TBabs_TA": p_BA,
           "principal_cos_top5": [float(s) for s in S[:5]],
           "max_cos": float(S[0]), "min_cos": float(S[-1])}
    p = out_path("finiten", "census_sep.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
