# -*- coding: utf-8 -*-
"""R1508-E: 类型矩阵 C 的「守恒律」搜索。

对固定 (n,m,三元组)，遍历全部连通图，收集 25 维类型矩阵向量 C，
求其在 Q 上的线性关系（kernel）。若存在非平凡的常系数恒等式，
即得到 (CS) 的代数骨架。

同时检验：S<=0 是否可由 kernel + pi>=0 推出。
"""
from __future__ import annotations

import itertools
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import part_pairs, matrix_from_pairs, stats, TYPES  # noqa: E402


def connected(n, edges):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for u, v in edges:
        a, b = f(u), f(v)
        if a != b:
            par[a] = b
    return len({f(i) for i in range(n)}) == 1


def collect(n, m, tri, limit=None, rng=None):
    import random
    allE = list(itertools.combinations(range(n), 2))
    combos = list(itertools.combinations(range(len(allE)), m))
    if limit and len(combos) > limit * 6:
        rng = rng or random.Random(12345)
        combos = rng.sample(combos, limit * 6)
    rows = []
    for idxs in combos:
        E = [allE[i] for i in idxs]
        if not connected(n, E):
            continue
        pi = part_pairs(n, E)
        C = matrix_from_pairs(n, pi, *tri)
        vec = [C[i][j] for i in range(5) for j in range(5)]
        rows.append(vec)
        if limit and len(rows) >= limit:
            break
    return rows


def rank_q(rows):
    """返回 (rank, 行阶梯基)."""
    M = [[Fraction(x) for x in r] for r in rows]
    nr = len(M)
    nc = 25
    piv = []
    r = 0
    for c in range(nc):
        p = None
        for i in range(r, nr):
            if M[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == nr:
            break
    return r, M[:r], piv


def kernel_basis(rows):
    r, R, piv = rank_q(rows)
    free = [c for c in range(25) if c not in piv]
    basis = []
    for fc in free:
        v = [Fraction(0)] * 25
        v[fc] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -R[i][fc]
        basis.append(v)
    return r, piv, basis


def show(v):
    terms = []
    for i, x in enumerate(v):
        if x != 0:
            terms.append(f"{x}*c[{TYPES[i//5]},{TYPES[i%5]}]")
    return " + ".join(terms)


def main():
    for (n, m, tri) in [(6, 8, (0, 1, 2)), (6, 7, (0, 1, 2)), (7, 9, (0, 1, 2)), (7, 10, (0, 1, 2))]:
        rows = collect(n, m, tri)
        if not rows:
            print(n, m, "no rows")
            continue
        r, piv, kb = kernel_basis(rows)
        Ss = []
        for v in rows:
            C = [[v[i * 5 + j] for j in range(5)] for i in range(5)]
            Ss.append(stats(C)["S"])
        print(f"\n=== n={n} m={m} tri={tri}  #graphs={len(rows)}  rank={r}/25  kernel_dim={len(kb)}"
              f"  S range [{min(Ss)},{max(Ss)}]")
        for v in kb:
            print("   KER:", show(v))


if __name__ == "__main__":
    main()
