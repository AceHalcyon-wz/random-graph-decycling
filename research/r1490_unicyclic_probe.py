# -*- coding: utf-8 -*-
"""
R1490 探针 — 纯 split 桶和 sum_{A: A,Abar 皆森林} eta(A) 在 U 单环（及一般小图）上的
精确整数读数：找 R1489-A 闭式向非森林 U 的外推形态。

约定（与 R1489 一致）：U 的边集，A 与 Abar=U\A 均须为森林；
x=[g~a], y=[g~b], z=[a~b]；五类 sigma=000,tau1=100,tau2=010,pi=001,iota=111；
eta(A) = sigma(A)*iota(Abar) - tau1(A)*tau2(Abar) - pi(A)*(1-iota(Abar)).
输出：桶和 S = sum_A eta(A)，并按 (type(A),type(Abar)) 给 25 桶计数。
"""
from __future__ import annotations
import itertools
import json
from collections import Counter
from pathlib import Path


class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False
        self.p[rx] = ry
        return True


def is_forest(n, edges):
    d = DSU(n)
    for u, v in edges:
        if not d.union(u, v):
            return False
    return True


def ctype(n, edges, g, a, b):
    d = DSU(n)
    for u, v in edges:
        d.union(u, v)
    x = d.find(g) == d.find(a)
    y = d.find(g) == d.find(b)
    z = d.find(a) == d.find(b)
    if x and y:
        return "I"          # iota 111
    if x:
        return "T1"         # 100
    if y:
        return "T2"         # 010
    if z:
        return "P"          # 001
    return "S"              # 000


def eta(tA, tB):
    iA, iB = tA == "I", tB == "I"
    return (1 if tA == "S" else 0) * iB - (1 if tA == "T1" else 0) * (1 if tB == "T2" else 0) \
        - (1 if tA == "P" else 0) * (1 - iB)


def bucket(n, edges, g, a, b, verbose=False):
    m = len(edges)
    tot = 0
    cnt = Counter()
    legit = 0
    for mask in range(1 << m):
        A = [edges[i] for i in range(m) if mask >> i & 1]
        if not is_forest(n, A):
            continue
        B = [edges[i] for i in range(m) if not (mask >> i & 1)]
        if not is_forest(n, B):
            continue
        legit += 1
        tA = ctype(n, A, g, a, b)
        tB = ctype(n, B, g, a, b)
        e = eta(tA, tB)
        tot += e
        cnt[(tA, tB)] += 1
    if verbose:
        print(f"  legit={legit}  sum={tot}")
        for k in sorted(cnt):
            v = eta(*k)
            if v:
                print(f"    {k}: count={cnt[k]} eta={v:+d} contrib={cnt[k]*v:+d}")
    return tot, legit, cnt


def cycle_graph(k):
    return [(i, (i + 1) % k) for i in range(k)]


def report(name, n, edges, g, a, b):
    tot, legit, cnt = bucket(n, edges, g, a, b)
    print(f"{name}: S={tot}  (legit {legit})")
    return tot


if __name__ == "__main__":
    out = {}
    # 纯环，三终端在环上不同位置
    for k in range(3, 9):
        E = cycle_graph(k)
        print(f"--- C_{k} ---")
        for g, a, b in [(0, 1, 2), (0, 1, 3 % k), (0, 2, 4 % k) if k >= 5 else (0, 1, 2)]:
            if len({g, a, b}) < 3:
                continue
            tot, legit, _ = bucket(k, E, g, a, b)
            print(f"  terminals ({g},{a},{b}): S={tot} legit={legit}")
            out[f"C{k}_{g}{a}{b}"] = tot
    # 环 + 悬挂（路径）终端
    print("--- C_3 with pendants ---")
    E = [(0, 1), (1, 2), (2, 0)]
    # 在顶点 0,1,2 各挂一条长度 L 的路径，终端取路径末端
    for L in (1, 2, 3):
        n = 3 + 3 * L
        edges = list(E)
        terms = []
        nxt = 3
        for s in (0, 1, 2):
            prev = s
            for _ in range(L):
                edges.append((prev, nxt))
                prev = nxt
                nxt += 1
            terms.append(prev)
        tot, legit, _ = bucket(n, edges, *terms)
        print(f"  L={L}: S={tot} legit={legit} m={len(edges)}")
        out[f"C3_pend{L}"] = tot
    print("--- theta (bicyclic) ---")
    # 两个端点 0,1 之间三条长度 2 的路（=K_{2,3}）
    n = 5
    E = [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]
    for g, a, b in [(2, 3, 4), (0, 2, 3), (2, 0, 3)]:
        tot, legit, _ = bucket(n, E, g, a, b)
        print(f"  terminals ({g},{a},{b}): S={tot} legit={legit}")
        out[f"K23_{g}{a}{b}"] = tot
    Path("logs/r1490_probe.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
