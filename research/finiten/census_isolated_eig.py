# -*- coding: utf-8 -*-
"""R627: census 孤立本征值 0.906 的本征函数结构（局部化/符号形态）——符号相消剩余线索。

R625: σ(T~)=[0,sup p_A=0.8814]+孤立点 0.906。本脚本测孤立点的本征向量 g:
①局部化(集中 δ 区域) vs 延展; ②符号形态(与 R555 全负+窄正带对照); ③与 p_A 的关系。
用法: python research/finiten/census_isolated_eig.py [c] [M] [N]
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

    evals, evecs = np.linalg.eig(T)
    idx = np.argsort(-np.abs(evals))
    ev = evals[idx]; evec = evecs[:, idx]
    print(f"顶本征值: {[f'{abs(z):.4f}' for z in ev[:5]]}")

    g = np.real(evec[:, 0])  # 孤立点 0.906 的本征向量
    # 局部化: 质量集中度
    a = np.abs(g)
    # 用分位数测局部化
    order_g = np.argsort(a)[::-1]
    cum = np.cumsum(a[order_g]) / a.sum()
    top10 = cum[int(0.1 * M)]; top50 = cum[int(0.5 * M)]
    print(f"\n=== 孤立本征向量结构 ===")
    print(f"  质量集中: 前10%箱含 {top10:.3f} 质量, 前50%箱含 {top50:.3f} 质量")
    # 符号形态
    frac_pos = float((g > 1e-8).mean()); frac_neg = float((g < -1e-8).mean())
    print(f"  符号: 正占比 {frac_pos:.3f} 负占比 {frac_neg:.3f}")
    # 本征向量 vs δ 的关系（符号随 δ）
    for q in (0.0, 0.2, 0.5, 0.8, 0.95, 1.0):
        i = int(q * (M - 1))
        print(f"    q={q:.2f} δ={mid[i]:+.4f} g={g[i]:+.4f}")
    # 与 p_A 的相关（孤立点是否与 p_A 的"尖端"相关）
    p = out_path("finiten", "census_isolated_eig.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"c": c, "M": M, "top_evals": [abs(z) for z in ev[:5]],
                   "top10_mass": float(top10), "top50_mass": float(top50),
                   "frac_pos": frac_pos, "frac_neg": frac_neg}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
