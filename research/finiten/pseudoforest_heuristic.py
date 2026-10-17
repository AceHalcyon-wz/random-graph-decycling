# -*- coding: utf-8 -*-
"""伪森林去环数的大 n 构造上界（贪心 + 局部搜索，F3 决定性实验的补充）。

动机（R61）：精确 ILP 限 n ≤ ~500，有限尺寸偏差与图间涨落混淆了极限位置。
本脚本用贪心 + 局部搜索在 n = 1e5–1e6 上构造小删除集 S，使 G−S 为伪森林，
给出 E0(G)/n 的构造上界（与 θ_RS=0.1348 和森林 SA 证书 0.1404 对照）：
  - 若贪心/局部搜索 ~0.135 < 0.1404 ⟹ 伪森林松弛确能省删 ⟹ 支持 θ_RS；
  - 若 ~0.140 ≈ 0.1404 ⟹ 伪森林与森林去环数几乎同值 ⟹ ρ ≈ 0.140（θ_RS 低估）。

伪森林判据（等价三形式，用并查集+环计数独立验证）：
  每连通分量 |E| ≤ |V|  ⟺  每分量 ≤1 环  ⟺  出度≤1 可定向。

贪心：剥叶（度 ≤1 免费）→ 2-核中反复删最高度顶点直至"全活顶点度=2"
（= 每分量恰一个环 = 伪森林）。局部搜索：在贪心解上尝试回插顶点。
"""
import argparse
import heapq
import sys
import time
from collections import deque

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.graphs import sample_er_edges, build_csr


def greedy_pseudoforest(start, nbr, nv):
    """返回删除集 S（list of int），使 V\\S 为伪森林。

    算法：剥叶（度<=1 免费）→ 剩余核中按最大度删顶点 → 每删一个重剥叶，
    直到核中所有活顶点度=2（每分量恰一环）。"""
    deg = np.diff(start).astype(np.int64).tolist()  # 每个顶点的度
    alive = [True] * nv
    dq = deque(i for i in range(nv) if deg[i] <= 1)
    heap = [(-deg[i], i) for i in range(nv) if deg[i] >= 2]
    heapq.heapify(heap)
    S = []

    def decrement(u):
        # 邻居被移除，u 的度减 1；降到 <=1 入剥叶队列，否则更新堆
        deg[u] -= 1
        if deg[u] <= 1:
            dq.append(u)
        else:
            heapq.heappush(heap, (-deg[u], u))

    def peel():
        while dq:
            v = dq.popleft()
            if not alive[v] or deg[v] > 1:
                continue
            alive[v] = False
            for u in nbr[start[v]:start[v + 1]]:
                if alive[u]:
                    decrement(u)

    peel()
    while heap:
        nd, v = heapq.heappop(heap)
        if not alive[v] or -nd != deg[v]:
            continue
        if deg[v] <= 2:
            # 最大度已 =2 ⟹ 所有活顶点度=2（核最小度≥2）⟹ 每分量恰一环，停止
            break
        alive[v] = False
        S.append(v)
        for u in nbr[start[v]:start[v + 1]]:
            if alive[u]:
                decrement(u)
        peel()
    return S


def is_pseudoforest(start, nbr, nv, S):
    """独立验证：V\\S 诱导子图每分量 |E| ≤ |V|（并查集 + 环计数）。"""
    sset = set(int(x) for x in S)
    parent = list(range(nv))
    cyc = [0] * nv  # 每分量已加环数（0/1）

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for v in range(nv):
        if v in sset:
            continue
        for u in nbr[start[v]:start[v + 1]]:
            if u > v and u not in sset:
                rv, ru = find(v), find(u)
                if rv == ru:
                    cyc[rv] += 1
                    if cyc[rv] > 1:
                        return False
                else:
                    if cyc[rv] + cyc[ru] > 1:
                        return False
                    parent[ru] = rv
                    cyc[rv] += cyc[ru]
    return True


def local_search(start, nbr, nv, S, budget=2000000):
    """在贪心解上尝试回插 S 中的顶点（若回插后仍为伪森林）。"""
    sset = set(S)
    # 用增量 is_pseudoforest 太贵，改用"试插 + 快判"：直接回插仅当不产生新多环。
    # 简化：随机尝试把 S 顶点移回 active，用并查集增量判环数。
    rng = np.random.default_rng(12345)
    parent = list(range(nv))
    cyc = [0] * nv

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    # 初始：active = V\S 的并查集
    for v in range(nv):
        if v not in sset:
            for u in nbr[start[v]:start[v + 1]]:
                if u > v and u not in sset:
                    rv, ru = find(v), find(u)
                    if rv == ru:
                        cyc[rv] += 1
                    else:
                        parent[ru] = rv
                        cyc[rv] += cyc[ru]

    def can_add(v):
        # v 当前不在 active；加入后其 active 邻居边须保持每分量 ≤1 环
        seen = {}
        for u in nbr[start[v]:start[v + 1]]:
            if u not in sset:
                r = find(u)
                seen[r] = seen.get(r, 0) + 1
        # v 作为新分量（cyc=0）连到各分量；同一分量被多条边连则在该分量形成环
        extra = 0
        tot_cyc = 0
        for r, cnt in seen.items():
            tot_cyc += cyc[r]
            extra += (cnt - 1)  # 同一分量的多余边，每条在该分量造一环
        return tot_cyc + extra <= 1  # 并入 v 后新分量环数 = sum(cyc)+extra ≤ 1

    def do_add(v):
        nonlocal parent, cyc
        # 合并 v 的 active 邻居分量
        rv = find(v)
        cyc[rv] = 0
        # 处理每条边
        for u in nbr[start[v]:start[v + 1]]:
            if u not in sset:
                ru = find(u)
                if ru == rv:
                    cyc[rv] += 1
                else:
                    parent[ru] = rv
                    cyc[rv] += cyc[ru]
        sset.discard(v)

    slist = list(S)
    rng.shuffle(slist)
    for v in slist:
        if can_add(v):
            do_add(v)
    return list(sset)


def run(n, c, seeds=5, ls=False):
    rows = []
    for s in range(seeds):
        rng = np.random.default_rng(1000 + s)
        u, v = sample_er_edges(n, c, rng)
        start, nbr = build_csr(n, u, v)
        t0 = time.time()
        S = greedy_pseudoforest(start, nbr, n)
        if ls:
            S = local_search(start, nbr, n, S)
        ok = is_pseudoforest(start, nbr, n, S)
        rows.append(dict(n=n, c=c, seed=s, E0=len(S), rho=len(S) / n,
                         verified=bool(ok), secs=time.time() - t0))
        print(f"n={n} c={c} seed={s} |S|={len(S)} rho={len(S)/n:.5f} "
              f"verified={ok} ({rows[-1]['secs']:.1f}s)", flush=True)
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100000)
    ap.add_argument("--c", type=float, default=3.0)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--ls", action="store_true", help="启用局部搜索")
    args = ap.parse_args()
    run(args.n, args.c, args.seeds, args.ls)
