# -*- coding: utf-8 -*-
"""R1500 公共机器：双森林染色枚举、B 中终端路径、Steiner 结构、路径贪心吸收。

约定与 r1490 系列一致：合法染色 = 边集二分 (A,B)，A、B 均为森林；
类型 S/T1/T2/P/I 由 x=[g~a], y=[g~b], z=[a~b] 决定。
"""
from __future__ import annotations
from collections import defaultdict, deque

TYPES = ("S", "T1", "T2", "P", "I")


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

    def union(self, u, v):
        ru, rv = self.find(u), self.find(v)
        if ru == rv:
            return False
        self.p[ru] = rv
        return True


def typ_edges(n, edges, g, a, b):
    d = DSU(n)
    for u, v in edges:
        d.union(u, v)
    x = d.find(g) == d.find(a)
    y = d.find(g) == d.find(b)
    z = d.find(a) == d.find(b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def eta(ta, tb):
    return (1 if ta == "S" else 0) * (1 if tb == "I" else 0) \
        - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0) \
        - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0))


def enum_colorings(n, E, g, a, b):
    """枚举全部合法双森林染色；返回 [(A,B,tA,tB)]。"""
    E = [e for e in E if e[0] != e[1]]
    m = len(E)
    out = []
    dA, dB = DSU(n), DSU(n)
    Aset, Bset = set(), set()

    def rec(i):
        if i == m:
            A = frozenset(Aset)
            B = frozenset(Bset)
            out.append((A, B, typ_edges(n, A, g, a, b), typ_edges(n, B, g, a, b)))
            return
        u, v = E[i]
        save = dA.p[:]
        if dA.union(u, v):
            Aset.add(E[i])
            rec(i + 1)
            Aset.discard(E[i])
        dA.p = save
        save = dB.p[:]
        if dB.union(u, v):
            Bset.add(E[i])
            rec(i + 1)
            Bset.discard(E[i])
        dB.p = save

    rec(0)
    return out


def forest_path(n, edges, s, t):
    """在森林 edges 中找 s-t 路径（边列表，按 s->t 顺序）；不存在返回 None。"""
    adj = defaultdict(list)
    for (u, v) in edges:
        adj[u].append((v, (u, v)))
        adj[v].append((u, (u, v)))
    prev = {s: None}
    dq = deque([s])
    while dq:
        x = dq.popleft()
        if x == t:
            break
        for y, e in adj[x]:
            if y not in prev:
                prev[y] = (x, e)
                dq.append(y)
    if t not in prev:
        return None
    path = []
    x = t
    while x != s:
        px, e = prev[x]
        path.append(e)
        x = px
    path.reverse()
    return path


def _verts(P):
    vs = set()
    for (u, v) in P:
        vs.add(u)
        vs.add(v)
    return vs


def steiner_info(n, E, A, B, g, a, b):
    """B 中三终端的最小 Steiner 子树分类。
    返回 ("star", v, {"gv":P,"av":P,"bv":P}) 或 ("path", mid, {"ga":P,"ab":P,...}) 或 None。"""
    Pga = forest_path(n, B, g, a)
    Pgb = forest_path(n, B, g, b)
    if Pga is None or Pgb is None:
        return None
    Tall = list(set(Pga) | set(Pgb))
    deg = defaultdict(int)
    for (u, v) in Tall:
        deg[u] += 1
        deg[v] += 1
    branch = [v for v in deg if deg[v] == 3]
    if branch:
        v = branch[0]
        Tset = set(Tall)
        Pgv = forest_path(n, list(Tset), v, g)
        Pav = forest_path(n, list(Tset), v, a)
        Pbv = forest_path(n, list(Tset), v, b)
        return ("star", v, {"gv": Pgv, "av": Pav, "bv": Pbv})
    Pab = forest_path(n, Tall, a, b)
    if Pgb is not None and a in _verts(Pgb):
        return ("path", a, {"ab": Pab, "ga": Pga})
    if Pga is not None and b in _verts(Pga):
        return ("path", b, {"ab": Pab, "gb": Pgb})
    return ("path", g, {"ga": Pga, "ab": Pab})


def absorb_path(n, A, P):
    """规范吸收：沿 P 从首端到尾端，加入所有使 A 保持森林的边（极大）。"""
    d = DSU(n)
    for (u, v) in A:
        d.union(u, v)
    S = []
    for (u, v) in P:
        if d.union(u, v):
            S.append((u, v))
    return S


def absorb_path_safe(n, A, P, g, a, b):
    """受限吸收：逐边加入，若加入会使 g,a,b 三终端同分量则拒绝并停止。
    保证 A∪S 森林且 A∪S 的三终端类型 ∈ {S,T1,T2,P}。"""
    d = DSU(n)
    for (u, v) in A:
        d.union(u, v)
    S = []
    for (u, v) in P:
        ru, rv = d.find(u), d.find(v)
        if ru == rv:
            continue
        save = d.p[:]
        d.union(u, v)
        if d.find(g) == d.find(a) == d.find(b):
            d.p = save
            break
        S.append((u, v))
    return S


def all_negative_images(n, A, B, g, a, b, max_out=64):
    """枚举受限吸收的全部负像：三条终端路径 × 两个方向 × 全部停止时刻。"""
    Pga = forest_path(n, B, g, a)
    Pgb = forest_path(n, B, g, b)
    Pab = forest_path(n, B, a, b)
    paths = [P for P in (Pga, Pgb, Pab) if P]
    out = set()
    for P in paths:
        for Q in (P, list(reversed(P))):
            d = DSU(n)
            for (u, v) in A:
                d.union(u, v)
            S = []
            for (u, v) in Q:
                ru, rv = d.find(u), d.find(v)
                if ru == rv:
                    continue
                save = d.p[:]
                d.union(u, v)
                ta = _typ_dsu(d, g, a, b)
                if ta == "I":
                    d.p = save
                    break
                S.append((u, v))
                A2 = frozenset(A) | frozenset(S)
                B2 = frozenset(B) - frozenset(S)
                tb = typ_edges(n, B2, g, a, b)
                if eta(ta, tb) < 0:
                    out.add((A2, B2))
                    if len(out) >= max_out:
                        return out
    return out


def _typ_dsu(d, g, a, b):
    x = d.find(g) == d.find(a)
    y = d.find(g) == d.find(b)
    z = d.find(a) == d.find(b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"
