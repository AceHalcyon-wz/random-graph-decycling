# -*- coding: utf-8 -*-
"""R1508-A: 纯 split 判据 (CS) 的「划分对引擎」。

核心观察（本轮新陈述，供独立复核）：
    S(U;g,a,b) 与全部类型计数 c_{tt'} 只依赖 **划分对分布**
        pi(P,Q) := #{合法二染 (A,B) : A 的连通划分 = P, B 的连通划分 = Q},
    而不依赖边级细节。且对任意合法染色，|P|+|Q| = n - r + 1（r = m-n+1）恒成立。

引擎输出：
    - 划分对分布 pi
    - 对任意终端三元组的 5x5 类型矩阵 c[tA][tB]
    - S、Delta := c_SI - c_PT1 - c_PT2 - c_T1T2、c_PS、c_PP

类型记号（与 §9.4 一致）：S={三终端全分离}, T1={g~a}, T2={g~b}, P={a~b}, I={全连通}。
eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I]).
"""
from __future__ import annotations

import itertools
from collections import defaultdict

TYPES = ("S", "T1", "T2", "P", "I")


# ---------------------------------------------------------------- rollback DSU
class RDSU:
    __slots__ = ("p", "sz", "h")

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n
        self.h = []

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] > self.sz[rb]:
            ra, rb = rb, ra
        self.p[ra] = rb
        self.sz[rb] += self.sz[ra]
        self.h.append((ra, rb))
        return True

    def snap(self):
        return len(self.h)

    def roll(self, k):
        while len(self.h) > k:
            ra, rb = self.h.pop()
            self.sz[rb] -= self.sz[ra]
            self.p[ra] = ra


def canon_partition(n, dsu):
    """把 DSU 的块结构写成规范形（按首次出现重标号）。"""
    lab = {}
    out = []
    for v in range(n):
        r = dsu.find(v)
        if r not in lab:
            lab[r] = len(lab)
        out.append(lab[r])
    return tuple(out)


def part_pairs(n, edges, cap=None):
    """枚举全部合法二染（两色类均为森林），返回 pi[(P,Q)] 计数。"""
    edges = [(u, v) for (u, v) in edges if u != v]
    m = len(edges)
    dA, dB = RDSU(n), RDSU(n)
    pi = defaultdict(int)

    def dfs(i):
        if i == m:
            pi[(canon_partition(n, dA), canon_partition(n, dB))] += 1
            return
        u, v = edges[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1)
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1)
        dB.roll(s)

    dfs(0)
    return dict(pi)


def blocks(P):
    d = defaultdict(list)
    for v, b in enumerate(P):
        d[b].append(v)
    return list(d.values())


def type_of_partition(P, g, a, b):
    pg, pa, pb = P[g], P[a], P[b]
    x = pg == pa
    y = pg == pb
    z = pa == pb
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def matrix_from_pairs(n, pi, g, a, b):
    C = [[0] * 5 for _ in range(5)]
    idx = {t: i for i, t in enumerate(TYPES)}
    for (P, Q), w in pi.items():
        C[idx[type_of_partition(P, g, a, b)]][idx[type_of_partition(Q, g, a, b)]] += w
    return C


def eta(ta, tb):
    return ((1 if ta == "S" else 0) * (1 if tb == "I" else 0)
            - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0)
            - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0)))


def stats(C):
    ix = {t: i for i, t in enumerate(TYPES)}
    S = sum(C[i][j] * eta(TYPES[i], TYPES[j]) for i in range(5) for j in range(5))
    c = lambda t, s: C[ix[t]][ix[s]]
    delta = c("S", "I") - c("P", "T1") - c("P", "T2") - c("T1", "T2")
    return dict(S=S, delta=delta, cPS=c("P", "S"), cPP=c("P", "P"),
                cSI=c("S", "I"), cT1T2=c("T1", "T2"), cPt1=c("P", "T1"), cPt2=c("P", "T2"))


def all_triples(n):
    return list(itertools.combinations(range(n), 3))


# ---------------------------------------------------------------- 基础校验
def _demo():
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cases = [("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
             ("K4", 4, K4),
             ("K4-e", 4, K4[:-1]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)])]
    for name, n, E in cases:
        pi = part_pairs(n, E)
        tot = sum(pi.values())
        print(f"{name}: n={n} m={len(E)} legit={tot} distinct (P,Q)={len(pi)}")
        for tri in all_triples(n):
            C = matrix_from_pairs(n, pi, *tri)
            st = stats(C)
            print("   tri", tri, st)


if __name__ == "__main__":
    _demo()
