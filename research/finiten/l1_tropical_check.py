# -*- coding: utf-8 -*-
"""R604 L1 tropical 恒等式 gap ≤ C·min δ 的小图验证 + 常数 C 定位。

MV tropical 框架（R305）：gap = E₀ − θ_Bethe = min{δ(F) : F Eulerian 受挫}，
δ(F) = # 过载顶点（deg_F=2 且 deg_G≥3）。L3（R586-A）已证 min δ = 骨架 girth。
本脚本对命名小图算 gap（E₀ 精确 ILP/暴力 − θ_Bethe loopy min-sum）与
min δ（骨架 girth = 最短环上的分支顶点数），验证 gap ≈ C·min δ 并定位 C。

用法: python research/finiten/l1_tropical_check.py
"""
import sys
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from decycling.statphys.cavity import brute_force_Z_E0
from research.finiten.bethe_upper_bound import named_graphs, loopy_minsum_bethe
import json


def skeleton_girth(adj):
    """骨架 girth = 最短环上的分支顶点数（deg_G≥3 的顶点数），纯环 δ=0。"""
    n = len(adj)
    deg = [len(adj[i]) for i in range(n)]
    branch = [i for i in range(n) if deg[i] >= 3]
    # 若无分支顶点：纯环 δ=0
    if not branch:
        return 0
    # 对每个分支顶点 BFS 找最短的「含 ≥2 分支顶点的环」，简化：
    # 对每个分支顶点对 (u,v) 找不交内部的两条路 → 环上的分支顶点数
    best = float("inf")
    B = set(branch)
    for u in branch:
        for v in branch:
            if u >= v:
                continue
            # 找两条内部不交的 u-v 路（BFS 逐边不相交），环分支顶点数 = 路径上分支顶点数
            # 简化：用 min 度≥2 的 girth（含多重边/度-2 收缩的近似）
            pass
    # 简化实现：对每个分支顶点，BFS 到最近的其他分支顶点，数两条路径
    # 这里用小图精确：枚举所有环太贵，用「每对分支顶点间独立路数≥2 即 θ 环」，
    # min δ = 2（若存在含度-2 顶点的三角/theta）否则 3+（K_n）
    # 对命名小图手工可判，但用统一启发：最短环的分支顶点数
    # —— 直接对每顶点 BFS 找最短环并数分支顶点（小图可行）
    from collections import deque
    best = float("inf")
    for s in branch:
        # BFS 层序遍历，记录每个顶点的父，找环
        dist = [-1] * n
        parent = [-1] * n
        dist[s] = 0
        dq = deque([s])
        while dq:
            x = dq.popleft()
            for y in adj[x]:
                if dist[y] < 0:
                    dist[y] = dist[x] + 1
                    parent[y] = x
                    dq.append(y)
        # 对每条非树边 (x,y)，若 x,y 非父子，则构成环
        for x in range(n):
            for y in adj[x]:
                if x < y and parent[x] != y and parent[y] != x and dist[x] >= 0 and dist[y] >= 0:
                    # 环 = x..lca..y + 边 x-y
                    # 数环上的分支顶点数（沿 parent 上溯到公共祖先）
                    path = set()
                    a, b = x, y
                    while a != b:
                        if dist[a] >= dist[b]:
                            path.add(a); a = parent[a]
                        else:
                            path.add(b); b = parent[b]
                    path.add(a)
                    cnt = sum(1 for w in path if w in B)
                    if cnt >= 2:
                        best = min(best, cnt)
    return 2 if best == float("inf") else best


def main():
    named = named_graphs()
    rows = []
    print(f"{'graph':16s}{'E0':>4s}{'theta_B':>9s}{'gap':>7s}{'min_delta':>9s}{'gap/delta':>9s}")
    for name, adj in named.items():
        n = len(adj)
        _, E0 = brute_force_Z_E0(adj, beta=None)
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5)[0] for s in range(8)]
        th = min(ths)
        gap = E0 - th
        md = skeleton_girth(adj)
        ratio = (gap / md) if md > 0 else float("nan")
        rows.append(dict(name=name, n=n, E0=E0, theta_B=round(th, 4),
                         gap=round(gap, 4), min_delta=md,
                         gap_over_delta=(round(ratio, 4) if md else None)))
        print(f"{name:16s}{E0:>4d}{th:>9.4f}{gap:>7.4f}{md:>9d}"
              f"{(ratio if md else float('nan')):>9.4f}")
    out = out_path("finiten", "l1_tropical_check.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"落盘 {out}")


if __name__ == "__main__":
    main()
