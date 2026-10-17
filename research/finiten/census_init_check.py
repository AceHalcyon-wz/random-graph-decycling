# -*- coding: utf-8 -*-
"""R731 诊断：census 谱对「初始化口径」的敏感性检验（新判据）。

背景/动机：形状递归 δ' = M − (S−1)⁺ 有**不变域 δ ≤ 1/2**（M ≤ max 输入）。但核心库
`popdyn_delta`/`census_rho` 的初始化取 U(−1,1)，含 δ>1/2 的非物理粒子；且 D-34 记录了
「max-拷贝 + 浮点上溢」造成 δ=1/2+ε 的伪原子（实测 13%）——**该伪原子会让「秩箱 box_of」
与「值箱 searchsorted(edge_vals)」在重复值处不自洽**（新踩坑候选 D-46），污染 census 矩阵
（顶箱行和 1.0、对角仅 0.06）。本脚本对同一 c 比较四种口径下的 ρ：
   init ∈ {U(−1,1), U(−1,1/2)} × clip ∈ {off, on(δ←min(δ,1/2))}
若四者一致 ⟹ 结论口径稳健；若显著不同 ⟹ 既有 census 数值须按不变域口径复核。

用法: python research/finiten/census_init_check.py [c] [M] [N] [iters] [burn] [seeds]
"""
import sys, json
import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_sum
from research.finiten.census_j_convention import census_j


def census_rho_init(c, init, clip, N=1 << 15, M=300, iters=80, burn=250, seed=0, conv='C1'):
    rng = np.random.default_rng(seed)
    if init == 'u01':
        d = rng.uniform(-1.0, 1.0, N)
    else:
        d = rng.uniform(-1.0, 0.5, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
        if clip:
            d = np.minimum(d, 0.5)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    ev = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    g = rng.normal(0.0, 1.0, M)
    g /= np.linalg.norm(g)
    factors = []
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, conv)
        gchild = g[box_of[flat]]
        sumJ = np.where(K == 0, 0.0, seg_sum(gchild * J, K, starts, N))
        dnew = delta_step(d, flat, starts, K, N)
        if clip:
            dnew = np.minimum(dnew, 0.5)
        bout = np.clip(np.searchsorted(ev, dnew, side='right') - 1, 0, M - 1)
        acc = np.zeros(M)
        ccc = np.zeros(M)
        np.add.at(acc, bout, sumJ)
        np.add.at(ccc, bout, 1.0)
        g = acc / np.maximum(ccc, 1.0)
        nrm = np.linalg.norm(g)
        if nrm > 0:
            g = g / nrm
            factors.append(nrm)
    lam = float(np.mean(np.log(factors[-120:])))
    at = float(np.mean(d >= 0.4999999))
    zero = float(np.mean(d == 0.0))
    return float(np.exp(lam)), lam, at, zero, float(d.max())


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 15)
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 80
    burn = int(sys.argv[5]) if len(sys.argv) > 5 else 250
    seeds = [int(x) for x in (sys.argv[6].split(',') if len(sys.argv) > 6 else ['0', '11', '22'])]
    res = {"c": c, "M": M, "N": N, "iters": iters, "burn": burn, "cells": {}}
    for init in ('u01', 'u05'):
        for clip in (False, True):
            rs = []
            for s in seeds:
                r, lam, at, zero, mx = census_rho_init(c, init, clip, N, M, iters, burn, s)
                rs.append((r, at, zero, mx))
                print(f"  init={init} clip={clip} seed={s}: rho={r:.4f} "
                      f"P(0.5)={at:.4f} P(0)={zero:.4f} max={mx:.8f}")
            arr = np.array([x[0] for x in rs])
            res["cells"][f"{init}_clip{int(clip)}"] = {
                "rho_mean": float(arr.mean()), "rho_std": float(arr.std()),
                "P_half_mean": float(np.mean([x[1] for x in rs])),
                "P_zero_mean": float(np.mean([x[2] for x in rs])),
                "max_mean": float(np.mean([x[3] for x in rs])),
            }
            print(f"== init={init} clip={clip}: rho = {arr.mean():.4f} +- {arr.std():.4f}")
    p = out_path("finiten", "census_init_check.json")
    with open(p, "w") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
