# -*- coding: utf-8 -*-
"""R646: census 递归中"非 max 正子"的本征函数值 g(δ_k) 的符号相关性 —— 符号相消的反相关机制。

符号相消的组合本质: 分支 B 的负和 -Σ g(δ_k), 若非 max 正子的 g(δ_k) 反相关(正负混合),
则 Σ g(δ_k) 相消 ⟹ 耦合谱收缩(R637 单程 1.69→耦合 0.906)。
本脚本: 提取本征函数 g, 测 N>1 条件下非 max 正子的 g(δ_k) 符号相关性。
用法: python research/finiten/census_anticorr.py [c] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
from research.finiten.census_j_convention import census_j


def main():
    c = 3.0
    N = 1 << 17
    M = 1500
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(250):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
    # 提取本征函数 g（幂迭代）
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    g = rng.normal(0.0, 1.0, M); g = g / np.linalg.norm(g)
    for t in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        gchild = g[box_of[flat]]
        sumJ = np.where(K == 0, 0.0, seg_sum(gchild * J, K, starts, N))
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        acc = np.zeros(M); cnt = np.zeros(M)
        np.add.at(acc, bout, sumJ); np.add.at(cnt, bout, 1.0)
        g = acc / np.maximum(cnt, 1.0)
        nrm = np.linalg.norm(g)
        if nrm > 0:
            g = g / nrm

    # 测 N>1 时非 max 正子的 g(δ_k) 符号相关性
    pair_corr = []
    n_pos = n_neg = 0
    for _ in range(60):
        flat, starts, K = draw_inputs(rng, N, c)
        dp = np.maximum(d[flat], 0.0)
        S = seg_sum(dp, K, starts, N)
        nz = np.flatnonzero((K > 0) & (S > 1.0))
        for i in nz:
            s, e = starts[i], starts[i] + K[i]
            seg = dp[s:e]
            pos = seg > 0
            if pos.sum() >= 2:
                # 非 max 正子的 g 值
                gvals = g[box_of[flat[s:e][pos]]]
                # 去掉 max 正子
                g_nonmax = gvals[gvals != gvals.max()] if len(gvals) > 1 else gvals
                if len(g_nonmax) >= 2:
                    for a in range(len(g_nonmax)):
                        for b in range(a + 1, len(g_nonmax)):
                            pair_corr.append(np.sign(g_nonmax[a]) * np.sign(g_nonmax[b]))
                for gv in g_nonmax:
                    if gv > 0:
                        n_pos += 1
                    elif gv < 0:
                        n_neg += 1
    pair_corr = np.array(pair_corr)
    frac_neg_pair = float((pair_corr < 0).mean()) if len(pair_corr) else 0.0
    frac_pos_pair = float((pair_corr > 0).mean()) if len(pair_corr) else 0.0
    print(f"非 max 正子 g(δ_k) 符号: 正 {n_pos} 负 {n_neg} (比例 {n_pos/(n_pos+n_neg+1e-9):.3f}:{n_neg/(n_pos+n_neg+1e-9):.3f})")
    print(f"非 max 正子对 g 符号: 反相关对比例 = {frac_neg_pair:.3f}, 正相关对比例 = {frac_pos_pair:.3f}")
    print(f"(反相关 > 正相关 ⟹ 负和 Σg 相消 ⟹ 符号相消机制)")
    p = out_path("finiten", "census_anticorr.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"n_pos": n_pos, "n_neg": n_neg, "frac_neg_pair": frac_neg_pair,
                   "frac_pos_pair": frac_pos_pair}, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
