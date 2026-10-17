# -*- coding: utf-8 -*-
"""第 175 轮 · 正则图诱导森林数二阶矩集中性探针（P1b/P2 正则图侧）。

## 动机
R173 发现正则图 θ_RS(d) ≈ b(d)（空腔 ≈ 一阶矩，差 ≤3e-4），暗示正则图
**无图间涨落**（度全同 ⟹ 无边数/度涨落），"退火=淬火"（一阶矩=空腔）几乎
精确。若正则图诱导森林数 X_k 在阈值附近**集中**（E[X²]/E[X]² = O(1)），
则一阶矩下界 b(d) 渐近精确 ⟹ φ(G_d)/n → b(d)（正则图 P1b/P2 达成，超越
文献 Feng-Zhou 2021 的窗口 [b,B]）。对照：ER 的比值发散（R79 伪森林 1.64→5.03、
R39 森林 α_P2 < α_d）。

## 探针
d=4 正则图（拒绝采样，d≤5 可用），n=10/12/14/16 各多种子，bitmask 枚举全部
诱导子图检查无圈，得 X_k 全分布；在阈值 k*≈(1−b(4))n≈0.666n 附近算比值
E[X_k²]/E[X_k]²（跨图平均），看是否随 n 发散（ER 行为）还是 O(1)（集中）。

用法: python research/finiten/regular_secondmoment_probe.py
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out          # noqa: E402
from decycling import graphs as GR               # noqa: E402

OUT = _out("finiten", "regular_secondmoment_probe.json")


def count_forests_by_size(n, u, v):
    """枚举全部 2^n 诱导子集，返回 X_k = #{S: |S|=k, G[S] 无圈}。"""
    # 邻接位掩码
    adj = np.zeros(n, dtype=np.int64)
    for a, b in zip(u, v):
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    X = np.zeros(n + 1, dtype=np.int64)
    for mask in range(1, 1 << n):
        # 只处理 mask 内的边，检测环（并查集）
        sz = bin(mask).count("1")
        # 快速环检测：DFS 栈
        parent = {}
        seen = set()
        has_cycle = False
        verts = [i for i in range(n) if mask >> i & 1]
        for s in verts:
            if s in seen:
                continue
            # BFS/DFS
            stack = [(s, -1)]
            seen.add(s)
            while stack and not has_cycle:
                x, p = stack.pop()
                nb = int(adj[x] & mask)
                while nb and not has_cycle:
                    b = (nb & -nb).bit_length() - 1
                    nb &= nb - 1
                    if b == p:
                        continue
                    if b in seen:
                        has_cycle = True
                        break
                    seen.add(b)
                    stack.append((b, x))
        if not has_cycle:
            X[sz] += 1
    return X


def ratio_at(Xlist, k):
    """跨图 E[X_k²]/E[X_k]²（Xlist 为每图一个 X_k 标量）。"""
    xs = np.array([X[k] for X in Xlist], dtype=np.float64)
    m = xs.mean()
    if m <= 0:
        return float("nan")
    return float((xs ** 2).mean() / m ** 2)


def main():
    d = 4
    b = 0.33389
    kstar = 1.0 - b
    print(f"d={d} 阈值 k*/n={kstar:.4f}")
    rows = {}
    for n, seeds in ((14, 20), (16, 12), (18, 8), (20, 5)):
        Xlist = []
        for sd in range(seeds):
            rng = np.random.default_rng(1000 + sd)
            u, v = GR.sample_regular_edges(n, d, rng)
            Xlist.append(count_forests_by_size(n, u, v))
        # 阈值附近 k 的比值
        kc = round(kstar * n)
        ks = range(max(1, kc - 2), min(n, kc + 3))
        rat = {int(k): ratio_at(Xlist, k) for k in ks}
        rows[n] = dict(seeds=seeds, kstar_round=kc, ratios=rat)
        print(f"  n={n:>2} k*≈{kc:>2}: " + "  ".join(
            f"k={k}:{r:.2f}" for k, r in rat.items()), flush=True)
    rows["meta"] = dict(d=d, b=b, note="正则图诱导森林数二阶矩比值（跨图平均）")
    with open(OUT, "w", encoding="utf-8") as f:
        import json
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
