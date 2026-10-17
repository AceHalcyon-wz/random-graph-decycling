# -*- coding: utf-8 -*-
"""第 177 轮 · 正则图二阶矩的重叠分解探针（验证 ν*=0）。

## 动机
R176 提出：正则图无度偏好 ⟹ 二阶矩最优重叠 ν*=0（S,T 不相交）⟹ E[X²]≈E[X]²=O(1)；
对照 ER 的 ν*≈0.85-0.95α（近恒同对，发散）。本探针直接验证：对 d=4 正则图，
E[X_k²]=Σ_a #{both 无圈, |S∩T|=a} 的贡献在哪个重叠 a 处达峰。

## 方法
n=12/13, d=4，枚举全部 |S|=|T|=k=⌈0.666n⌉ 的 (S,T) 对（按重叠 a 分层），
统计 G[S], G[T] 同时无圈的对数 N(a)；N(a)/总对数 = P(both 无圈|重叠 a)。
峰位置 ⟹ 最优重叠 ν*。

用法: python research/finiten/regular_overlap_probe.py
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out          # noqa: E402
from decycling import graphs as GR               # noqa: E402

OUT = _out("finiten", "regular_overlap_probe.json")


def acyclic(mask, adj, n):
    """判断 G[mask] 是否无圈（并查集，只含 mask 内边）。"""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    verts = [i for i in range(n) if mask >> i & 1]
    vset = set(verts)
    for i in verts:
        nb = int(adj[i] & mask)
        while nb:
            b = (nb & -nb).bit_length() - 1
            nb &= nb - 1
            if b > i:  # 每边只处理一次
                continue
            ri, rb = find(i), find(b)
            if ri == rb:
                return False
            parent[ri] = rb
    return True


def overlap_probe(n, d, k, rng):
    u, v = GR.sample_regular_edges(n, d, rng)
    adj = np.zeros(n, dtype=np.int64)
    for a, b in zip(u, v):
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    # 预计算所有 |S|=k 的子集是否无圈
    sub = [m for m in range(1 << n) if bin(m).count("1") == k]
    ok = np.array([acyclic(m, adj, n) for m in sub], dtype=bool)
    # 对每个 a，统计 both 无圈的 (S,T) 对数
    N = {}
    tot = {}
    for i, m in enumerate(sub):
        for j, m2 in enumerate(sub):
            a = bin(m & m2).count("1")
            tot[a] = tot.get(a, 0) + 1
            if ok[i] and ok[j]:
                N[a] = N.get(a, 0) + 1
    return N, tot, int(ok.sum())


def main():
    d = 4
    print(f"d={d} 重叠分解（both 无圈对数 N(a) vs 总对数 tot(a)）")
    rows = {}
    for n, k, seeds in ((12, 6, 20), (13, 6, 8), (14, 7, 6)):
        acc_N, acc_tot = {}, {}
        for sd in range(seeds):
            rng = np.random.default_rng(2000 + sd)
            N, tot, _ = overlap_probe(n, d, k, rng)
            for a, v in N.items():
                acc_N[a] = acc_N.get(a, 0) + v
            for a, v in tot.items():
                acc_tot[a] = acc_tot.get(a, 0) + v
        probs = {a: acc_N.get(a, 0) / acc_tot[a] for a in acc_tot}
        rows[n] = dict(k=k, seeds=seeds, N=acc_N, tot=acc_tot, prob=probs)
        print(f"  n={n} k={k}: " + "  ".join(
            f"a={a}:{probs[a]:.2e}" for a in sorted(probs)))
    rows["meta"] = dict(d=d, note="正则图二阶矩重叠分解：P(both 无圈|重叠 a)")
    with open(OUT, "w", encoding="utf-8") as f:
        import json
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
