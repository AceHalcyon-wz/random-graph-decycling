# -*- coding: utf-8 -*-
"""R697: d=5 β* 解码 + 剥叶 —— 正则存在半支的构造(阈值删除 + 剥级联)。

R690: 阈值解码(删 q0 最大 23 顶点)留环残留。本脚本加剥叶(删度<=1 顶点, 定理 D 机制),
看总删除密度是否趋近 θ_RS(5)=0.37838(而非族顶 0.375)。
用法: python research/statphys/d5_decode2.py [n]
"""
import sys, json
from collections import deque
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.graphthy import graphs as gph
from decycling.statphys.cavity import instance_bp_build, instance_bp_run
from decycling.paths import out as out_path


def vertex_empty_prob(g, q0, qR, beta):
    n, src, dst, start = g["n"], g["src"], g["dst"], g["start"]
    Q = np.maximum(q0 + qR, 1e-300)
    lnQ = np.log(Q)
    r = (1.0 - q0) / Q
    Tsum = np.zeros(n); Rsum = np.zeros(n)
    np.add.at(Tsum, dst, lnQ)
    np.add.at(Rsum, dst, r)
    w0 = np.exp(-beta); wR = np.exp(Tsum); wX = wR * Rsum
    return w0 / np.maximum(w0 + wR + wX, 1e-300)


def peel(n, u, v, S):
    """删 S 后剥叶(删度<=1 顶点), 返回最终删除集。"""
    removed = set(S)
    adj = [[] for _ in range(n)]
    for a, b in zip(u, v):
        if a not in removed and b not in removed:
            adj[int(a)].append(int(b)); adj[int(b)].append(int(a))
    deg = {i: len(adj[i]) for i in range(n) if i not in removed}
    q = deque(i for i in deg if deg[i] <= 1)
    while q:
        x = q.popleft()
        if x in removed:
            continue
        removed.add(x)
        for w in adj[x]:
            if w not in removed:
                deg[w] -= 1
                if deg[w] <= 1:
                    q.append(w)
    return removed


def main():
    d = 5; beta = 15.5
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    res = []
    for seed in range(3):
        rng = np.random.default_rng(seed)
        lo, hi = gph.sample_regular_edges_swap(n, d, rng)
        u = lo.astype(np.int64); v = hi.astype(np.int64)
        g = instance_bp_build(n, u, v)
        q0, qR, iters, diff, conv = instance_bp_run(g, beta, seed=0, damp=0.4)
        p_del = vertex_empty_prob(g, q0, qR, beta)
        k = int(round(n * 0.37838))
        order = np.argsort(-p_del)
        S0 = set(order[:k].tolist())
        S = peel(n, u, v, S0)
        res.append({"seed": seed, "del_frac": len(S) / n, "conv": bool(conv)})
        print(f"seed={seed}: 阈值删{k} + 剥叶 → 总删{len(S)} 密度={len(S)/n:.4f} "
              f"(θ_RS=0.37838, 族顶=0.375)", flush=True)
    p = out_path("cavity", "d5_decode2.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
