# -*- coding: utf-8 -*-
"""R551 census 算子本征函数形状提取（tilt 结构显微）。

从 census_j_convention 的忠实口径幂迭代中，额外保留收敛后的本征函数 g（δ-分位箱
上的场），输出 g 随 δ 分位的形状——用于猜测本征函数的解析形态（tilt：低 δ 正/高 δ 负），
进而把 ρ(T̃) 的谱半径问题化为"tilt 函数 + 两分支（选择−负和）"的可解结构。

用法: python research/finiten/census_eigfunc.py [c...]
"""
import sys
import json

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path                      # noqa: E402
from research.finiten.delta_popdyn_lyapunov import (              # noqa: E402
    draw_inputs, delta_step, seg_max, seg_sum)
from research.finiten.census_j_convention import census_j         # noqa: E402


def eigfunc(c, conv='C1', N=1 << 17, M=1500, iters=400, burn=300, seed=0):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    g = rng.normal(0.0, 1.0, M)
    g = g / np.linalg.norm(g)
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, conv)
        gchild = g[box_of[flat]]
        sumJ = np.where(K == 0, 0.0, seg_sum(gchild * J, K, starts, N))
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        acc = np.zeros(M)
        cnt = np.zeros(M)
        np.add.at(acc, bout, sumJ)
        np.add.at(cnt, bout, 1.0)
        g = acc / np.maximum(cnt, 1.0)
        nrm = np.linalg.norm(g)
        if nrm > 0:
            g = g / nrm
    box_mid = np.array([0.5 * (edge_vals[b] + edge_vals[b + 1]) for b in range(M)])
    return box_mid, g


def main():
    cs = [float(x) for x in sys.argv[1:]] or [3.0]
    res = {}
    qs = [0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 1.0]
    for c in cs:
        mid, g = eigfunc(c)
        idx = np.argsort(mid)
        mid_s, g_s = mid[idx], g[idx]
        row = {}
        for q in qs:
            i = int(q * (len(mid_s) - 1))
            row[f"q{q:.2f}"] = {"delta": float(mid_s[i]), "g": float(g_s[i])}
        res[str(c)] = row
        print(f"c={c}:")
        for q in qs:
            print(f"  q={q:.2f}  delta={mid_s[int(q*(len(mid_s)-1))]:+.4f}  "
                  f"g={g_s[int(q*(len(mid_s)-1))]:+.4f}")
    p = out_path("finiten", "census_eigfunc.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == '__main__':
    main()
