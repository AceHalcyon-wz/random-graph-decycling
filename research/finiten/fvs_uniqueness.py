# -*- coding: utf-8 -*-
"""第 55 轮：大 n 的 FVS 唯一性验证（SA 多样本重叠）。

R54 发现小 n 的 FVS 唯一。本脚本用 SA 多个 seed 找大 n（c=3）的 FVS，
比较重叠：若高度重叠（对称差小）⟹ FVS 接近唯一（假设 U）；低重叠 ⟹ 多重。
"""
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges, two_core_np
from decycling.statphys.sa import greedy_fvs, sa_fvs, verify_fvs


def adj_from_edges(n, ei, ej):
    adj = [[] for _ in range(n)]
    for a, b in zip(ei.tolist(), ej.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    return adj


def run(n, c, seeds, sweeps=400):
    rng = np.random.default_rng(20260903)
    ei, ej = sample_er_edges(n, c, rng)
    alive, ae, n_core, m_core, dc = two_core_np(n, ei, ej)
    adj = adj_from_edges(n, ei, ej)
    print(f"c={c} n={n}: 2-核 {n_core} 顶点 {m_core} 边")
    # 只对核上的 FVS：核外顶点必在森林
    core_set = set(np.flatnonzero(alive).tolist())
    # greedy 初值
    S0 = greedy_fvs(adj, n)
    S0 = [v for v in S0 if v in core_set]
    print(f"  greedy |S0|={len(S0)}  (核上)")
    fvs_list = []
    for seed in seeds:
        S = sa_fvs(adj, n, S0, seed, sweeps=sweeps)
        S = [v for v in S if v in core_set]
        assert verify_fvs(adj, n, S), "SA 输出非 FVS"
        fvs_list.append(set(S))
        print(f"  seed={seed}: |S|={len(S)}")
    # 重叠：两两对称差
    m = len(fvs_list)
    for i in range(m):
        for j in range(i + 1, m):
            sym = len(fvs_list[i] ^ fvs_list[j])
            inter = len(fvs_list[i] & fvs_list[j])
            print(f"  S{i} vs S{j}: 对称差={sym} 交集={inter} "
                  f"Jaccard={inter/len(fvs_list[i]|fvs_list[j]):.3f}")
    return fvs_list


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 800
    c = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
    seeds = list(range(6))
    run(n, c, seeds)
