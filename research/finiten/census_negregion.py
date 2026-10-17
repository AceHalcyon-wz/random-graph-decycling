# -*- coding: utf-8 -*-
"""R637: census 孤立本征值 = TBabs 负区传播率 —— 测负区子矩阵谱。

R627: 孤立点 0.906 本征向量局部化负 δ 区(p_A=0)。本脚本测 TBabs 的
"负区(δ'<0)←正子(δ_k>0)" 子矩阵的谱半径, 对照孤立点 0.906。
若一致 ⟹ 孤立点 = 负区传播率 = E[Σg(δ_k)|N>1] 的谱。
用法: python research/finiten/census_negregion.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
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
    mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
    # 负区(δ'<0) 输出, 正子(δ_k>0) 输入
    neg_out = mid < 0.0
    pos_in = mid > 0.0
    # TBabs 负区子矩阵 = TBabs[neg_out, pos_in] (从正子到负区)
    sub = TBabs[np.ix_(neg_out, pos_in)]
    s = np.linalg.svd(sub, compute_uv=False)
    print(f"=== TBabs 负区子矩阵 (|负区|={neg_out.sum()}, |正子区|={pos_in.sum()}) ===")
    print(f"  谱范数 σ1={s[0]:.4f} σ2={s[1]:.4f} (负区传播率的度量)")
    # 完整 T~ 谱
    T = TA - TBabs
    ev = np.sort(np.linalg.eigvals(T))[::-1]
    print(f"  对照: ρ(T~)={abs(ev[0]):.4f}, sup p_A={np.diag(TA).max():.4f}")
    res = {"c": c, "neg_out": int(neg_out.sum()), "pos_in": int(pos_in.sum()),
           "sigma1_neg_sub": float(s[0]), "rho_T": float(abs(ev[0]))}
    p = out_path("finiten", "census_negregion.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
