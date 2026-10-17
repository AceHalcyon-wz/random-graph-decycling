"""R419：conj:gapnu（E₀−θ_B ≤ ν）的穷举验证 —— n≤5 全图 + n=6 随机。

对每个图：E₀（成对因子 ILP）、θ_B（loopy min-sum 多种子取 min）、ν（精确最大不交环数，
小 n 用子集枚举）。验证 E₀−θ_B ≤ ν。输出违例清单（若有）与统计。
"""
from __future__ import annotations

import itertools
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out                                     # noqa: E402
from research.finiten.pf_relax_gap import ilp_pf_decycling, two_core  # noqa: E402
from research.finiten.loopy_vectorized import LoopyStructure, loopy_vec  # noqa: E402


def all_edges(n):
    return list(itertools.combinations(range(n), 2))


def theta_b(adj, seeds=30, iters=20000):
    st = LoopyStructure(adj)
    best = np.inf
    for s in range(seeds):
        tb, diff, _, _, _ = loopy_vec(st, seed=3000 + s, damp=0.5,
                                      iters=iters, tol=1e-12)
        if diff < 1e-8:
            best = min(best, tb)
    return best


def nu_exact(n, edges):
    """最大顶点不交环数（小 n 子集枚举）。"""
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    # 枚举所有环（DFS），再求最大不交集合
    cycles = []
    for s in range(n):
        # DFS 找从 s 出发的环
        stack = [(s, 1 << s, s)]
        while stack:
            u, mask, prev = stack.pop()
            nb = adj[u]
            while nb:
                b = nb & -nb
                v = b.bit_length() - 1
                nb ^= b
                if v == s and mask.bit_count() >= 3:
                    cycles.append(mask)
                elif v > s and not (mask & b):  # 避免重复 + 保序
                    stack.append((v, mask | b, u))
    # 去重
    cycles = list(set(cycles))
    # 最大不交集合（贪心按大小升序，小 n 足够接近；精确用 ILP 风格 DFS）
    best = 0
    cycles.sort(key=lambda c: c.bit_count())
    def dfs(i, used, cnt):
        nonlocal best
        if cnt + (len(cycles) - i) <= best:
            return
        if i == len(cycles):
            best = max(best, cnt)
            return
        dfs(i + 1, used, cnt)
        c = cycles[i]
        if not (used & c):
            dfs(i + 1, used | c, cnt + 1)
    dfs(0, 0, 0)
    return best


def run(nmax=5, nrand=100, rng_seed=0):
    viol = []
    stats = []
    rng = np.random.default_rng(rng_seed)
    # n ≤ nmax 全图
    for n in range(3, nmax + 1):
        edges_all = all_edges(n)
        total = 0
        for mask in range(1 << len(edges_all)):
            edges = [edges_all[i] for i in range(len(edges_all))
                     if mask >> i & 1]
            nc, sub = two_core(n, edges)
            if nc < 3:
                continue
            total += 1
            adj = [[] for _ in range(nc)]
            for u, v in sub:
                adj[u].append(v)
                adj[v].append(u)
            E0 = ilp_pf_decycling(nc, sub)
            tb = theta_b(adj)
            nu = nu_exact(nc, sub)
            gap = E0 - tb
            if gap > nu + 1e-6:
                viol.append(dict(n=n, edges=edges, E0=E0, tb=float(tb),
                                 nu=nu, gap=float(gap)))
                print("VIOLATION n=%d edges=%s E0=%d tb=%.3f nu=%d"
                      % (n, edges, E0, tb, nu), flush=True)
        print(f"n={n} 全图 {total} 例（核≥3）检查完", flush=True)
    # n = 6,7 随机
    for n, cnt in ((6, 200), (7, 80)):
        for t in range(cnt):
            edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                     if rng.random() < 0.4]
            nc, sub = two_core(n, edges)
            if nc < 3:
                continue
            adj = [[] for _ in range(nc)]
            for u, v in sub:
                adj[u].append(v)
                adj[v].append(u)
            E0 = ilp_pf_decycling(nc, sub)
            tb = theta_b(adj)
            nu = nu_exact(nc, sub)
            gap = E0 - tb
            if gap > nu + 1e-6:
                viol.append(dict(n=n, edges=edges, E0=E0, tb=float(tb),
                                 nu=nu, gap=float(gap)))
                print("VIOLATION n=%d edges=%s E0=%d tb=%.3f nu=%d"
                      % (n, edges, E0, tb, nu), flush=True)
        print(f"n={n} 随机 {cnt} 例检查完", flush=True)
    path = out("finiten", "gapnu_exhaustive.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(dict(violations=viol, n_viol=len(viol)), fh, indent=1)
    print(f"\n总违例数 = {len(viol)}；落盘 {path}")
    return viol, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=5)
    ap.add_argument("--nrand", type=int, default=100)
    a = ap.parse_args()
    run(a.nmax, a.nrand)


def run_big(ns=(8, 9, 10), ps=(0.25, 0.4, 0.55, 0.7), per=40, seed=42):
    """R420：n=8..10 密度扫描反例搜索（精确 nu）。"""
    rng = np.random.default_rng(seed)
    viol = 0
    tot = 0
    for n in ns:
        for p in ps:
            for t in range(per):
                edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                         if rng.random() < p]
                nc, sub = two_core(n, edges)
                if nc < 3:
                    continue
                adj = [[] for _ in range(nc)]
                for u, v in sub:
                    adj[u].append(v)
                    adj[v].append(u)
                E0 = ilp_pf_decycling(nc, sub)
                tb = theta_b(adj, seeds=40, iters=30000)
                nu = nu_exact(nc, sub)
                gap = E0 - tb
                tot += 1
                if gap > nu + 1e-6:
                    viol += 1
                    print(f"VIOLATION n={n} p={p} t={t} E0={E0} gap={gap:.3f} "
                          f"nu={nu} edges={edges}", flush=True)
        print(f"n={n} 完成", flush=True)
    path = out("finiten", "gapnu_big.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(dict(n_viol=viol, n_tot=tot), fh, indent=1)
    print(f"\n总 {tot} 例, 违例 {viol}; 落盘 {path}")
    return viol, tot, path
