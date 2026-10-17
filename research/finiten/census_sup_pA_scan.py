# -*- coding: utf-8 -*-
"""R629: sup p_A(c) 的 c 依赖 —— "乘法算子半支"的有效域 vs ρ(T~;c) 的有效域(c≲7)。

R622: sup p_A=0.8814<1 @c=3。本脚本扫 c∈[1.5,8], 测 sup p_A(c)=max diag TA(clip)。
若 sup p_A(c)<1 对 c≲7 成立, 则"乘法算子半支"与 ρ<1 同有效域。
用法: python research/finiten/census_sup_pA_scan.py
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def sup_pA(c, M, N, iters):
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64); box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    TA = np.zeros((M, M)); cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = np.minimum(delta_step(d, flat, starts, K, N), 0.5)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K); boxchild = box_of[flat]
        pos = J > 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    return float(np.diag(TA).max())


def main():
    M = 300; N = 1 << 16; iters = 100
    res = {}
    for c in (1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 6.5, 7.0, 8.0):
        sp = sup_pA(c, M, N, iters)
        res[str(c)] = sp
        print(f"c={c}: sup p_A={sp:.4f}  (ρ(T~) 对照: 0.86/0.95/0.91/0.98/0.98/0.99/1.33@7/1.94@8)")
    p = out_path("finiten", "census_sup_pA_scan.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
