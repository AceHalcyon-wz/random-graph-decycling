# -*- coding: utf-8 -*-
"""R1510-B-1: GAP-61（爬升引理）引擎 —— 精确整数、双实现自检。

目的
  对给定 (n, edges, (g,a,b)) 计算
    S(U;g,a,b)            —— 主文档 §9.4 的纯 split 泛函
    Delta_e = S(U+e)-S(U) —— 对任一"新边" e=(u,v)（可为非边，也可为平行边）
  并提供 U 的全部合法染色的向量化表示（供 r1510b_probe / r1510b_core10 批量用）。

定义（同 §9.4；实现口径）
  合法染色 = 有序二染色 (A,B)，A、B 均无圈（多重图：两条平行边同色即为 2-环 -> 非法；禁自环）。
  类型：由 g,a,b 在 A（或 B）中的连通关系决定
    I : 三者全连通； T1: g~a 且 g!~b； T2: g~b 且 g!~a；
    P : a~b 且 g 与二者均不连通； S : 两两不连通。
  eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I])
  S(U;g,a,b) = sum_{合法 (A,B)} eta(t_A,t_B)

Delta 的两条独立实现（自检对撞）
  A) 直接差：S(U+e) 全枚举 - S(U) 全枚举（U+e 的边表 = edges+[e]）。
  B) 扩展式：对 U 的每个合法染色 x=(A,B)，记
        alpha(x)=[u,v 在 A 中不同分量]、beta(x)=[u,v 在 B 中不同分量]，
     U+e 的合法染色 = {(A+e,B): alpha=1} ∪ {(A,B+e): beta=1}（"去掉 e" 映射的纤维 = alpha+beta）。
     故  S(U+e) = sum_x [ alpha*eta(t_A',t_B) + beta*eta(t_A,t_B') ]，
     其中 t_A' 为 A 中合并 u,v 分量后的类型（alpha=1 时）。
     （注：S(U+e)-S(U) = sum_x[alpha*dA + beta*dB] + sum_{alpha+beta=2}eta - sum_{alpha+beta=0}eta；
      只有 alpha+beta=1 对一切 x 成立时才等于 Lead 给出的简式——见 r1510b_leadid.py 判决。）

判据 / 自检（__main__）
  (i)  S 与 r1509a_pp_engine.part_pairs 的划分对口径逐例一致（零失配）；
  (ii) Delta_ext 与 Delta_direct 逐例一致（零失配）；
  (iii) 已知锚点：K4、C4、K33 的 S 值打印并与 r1509a demo 对照。
复跑命令
  C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1510b_engine.py
"""
from __future__ import annotations

import itertools
import random
import sys
from pathlib import Path

TYPES = ("S", "T1", "T2", "P", "I")


# ---------------------------------------------------------------- rollback DSU
class RDSU:
    """回滚式并查集（禁路径压缩，D-117/D-169）。"""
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

    def labels(self):
        n = len(self.p)
        mp = {}
        out = [0] * n
        for v in range(n):
            r = self.find(v)
            if r not in mp:
                mp[r] = len(mp)
            out[v] = mp[r]
        return tuple(out)


def legal_masks(n, edges):
    """全部合法染色的 A-边掩码（位 j 对应 edges[j]；0 = 边在 B）。"""
    m = len(edges)
    dA, dB = RDSU(n), RDSU(n)
    out = []

    def dfs(i, mask):
        if i == m:
            out.append(mask)
            return
        u, v = edges[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1, mask | (1 << i))
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1, mask)
        dB.roll(s)

    dfs(0, 0)
    return out


def labels_from_mask(n, edges, mask):
    """返回 (A 的规范标注, B 的规范标注)。"""
    dA, dB = RDSU(n), RDSU(n)
    for j, (u, v) in enumerate(edges):
        ok = dA.union(u, v) if (mask >> j) & 1 else dB.union(u, v)
        assert ok, "mask 非法"
    return dA.labels(), dB.labels()


def type_of(part, g, a, b):
    pg, pa, pb = part[g], part[a], part[b]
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


def eta(ta, tb):
    return ((1 if ta == "S" else 0) * (1 if tb == "I" else 0)
            - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0)
            - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0)))


def type_after_merge(part, u, v, g, a, b):
    """在划分 part 中把 u,v 所在块合并后的类型（不构造新数组，O(1)）。"""
    pu, pv = part[u], part[v]
    if pu == pv:
        return type_of(part, g, a, b)
    # 合并后：x 与 y 同块 iff 原同块 或 两者都在 {pu,pv}
    def same(x, y):
        px, py = part[x], part[y]
        if px == py:
            return True
        return (px == pu or px == pv) and (py == pu or py == pv)

    x = same(g, a)
    y = same(g, b)
    z = same(a, b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


# ---------------------------------------------------------------- 标量引擎
def all_labels(n, edges, masks=None):
    if masks is None:
        masks = legal_masks(n, edges)
    return masks, [labels_from_mask(n, edges, mk) for mk in masks]


def S_of(n, edges, g, a, b, labs=None):
    """S(U;g,a,b)（标量，参考实现）。传入 labs 可省去重复枚举。"""
    if labs is None:
        labs = all_labels(n, edges)[1]
    return S_with_labels(n, labs, g, a, b)


def S_with_labels(n, labs, g, a, b):
    return sum(eta(type_of(pa, g, a, b), type_of(pb, g, a, b)) for pa, pb in labs)


def delta_ext(n, labs, e, g, a, b):
    """Delta_e S 的扩展式（实现 B）。labs = [(pa,pb), ...]。

    逐染色贡献 = (alpha? eta(合并A) : 0) + (beta? eta(合并B) : 0) - eta(原)。
    alpha=beta=0 时贡献 = -eta(x)（U+e 中该染色无扩张，但被 S(U) 计入）。
    合并两个常量可得 Delta = sum_{alpha=1}[eta'-eta] + sum_{beta=1}[eta''-eta]
                              + sum_{alpha=beta=1} eta - sum_{alpha=beta=0} eta。
    """
    u, v = e
    tot = 0
    for pa, pb in labs:
        al = 1 if pa[u] != pa[v] else 0
        be = 1 if pb[u] != pb[v] else 0
        ta, tb = type_of(pa, g, a, b), type_of(pb, g, a, b)
        tot -= eta(ta, tb)
        if al:
            tot += eta(type_after_merge(pa, u, v, g, a, b), tb)
        if be:
            tot += eta(ta, type_after_merge(pb, u, v, g, a, b))
    return tot


def delta_direct(n, edges, e, g, a, b):
    return S_of(n, list(edges) + [e], g, a, b) - S_of(n, edges, g, a, b)


# ---------------------------------------------------------------- 图工具
def connected(n, edges):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for u, v in edges:
        ra, rb = f(u), f(v)
        if ra != rb:
            par[ra] = rb
    return len({f(i) for i in range(n)}) == 1


def core2(n, edges):
    """2-核（迭代剥度<2）。多重图口径：平行边各计 1 度。"""
    import collections
    deg = [0] * n
    adj = [[] for _ in range(n)]
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
        adj[u].append(v)
        adj[v].append(u)
    q = collections.deque([i for i in range(n) if deg[i] < 2])
    inC = [True] * n
    while q:
        x = q.popleft()
        if not inC[x]:
            continue
        inC[x] = False
        for y in adj[x]:
            if inC[y]:
                deg[y] -= 1
                if deg[y] < 2:
                    q.append(y)
    return inC


def degrees(n, edges):
    d = [0] * n
    for u, v in edges:
        d[u] += 1
        d[v] += 1
    return d


# ---------------------------------------------------------------- 自检
def _selftest():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from r1509a_pp_engine import part_pairs, matrix_from_pairs, stats  # noqa: E402

    rng = random.Random(20261017)
    # (iii) 锚点
    cases = [("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
             ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
             ("K4-e", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)])]
    print("== 锚点 S 值 ==")
    for name, n, E in cases:
        print(f"  {name}: n={n} m={len(E)} S(0,1,2)={S_of(n, E, 0, 1, 2)}")

    # (i) 与 r1509a 划分对引擎对撞
    bad = 0
    trials = 0
    for n in range(3, 7):
        pairs = list(itertools.combinations(range(n), 2))
        for _ in range(60):
            m = rng.randint(n - 1, min(2 * n - 4, len(pairs)))
            E = rng.sample(pairs, m)
            if not connected(n, E):
                continue
            pi = part_pairs(n, E)
            triples = list(itertools.combinations(range(n), 3))
            for tri in rng.sample(triples, min(4, len(triples))):
                s1 = S_of(n, E, *tri)
                s2 = stats(matrix_from_pairs(n, pi, *tri))["S"]
                trials += 1
                if s1 != s2:
                    bad += 1
                    print("MISMATCH S", n, E, tri, s1, s2)
    print(f"== S 对撞: {trials} 例, 失配 {bad} ==")

    # (ii) Delta 两实现
    bad2 = 0
    trials2 = 0
    for n in range(4, 8):
        pairs = list(itertools.combinations(range(n), 2))
        for _ in range(40):
            m = rng.randint(n - 1, min(2 * n - 5, len(pairs)))
            if m < n - 1:
                continue
            E = rng.sample(pairs, m)
            if not connected(n, E):
                continue
            masks = legal_masks(n, E)
            labs = [labels_from_mask(n, E, mk) for mk in masks]
            triples = list(itertools.combinations(range(n), 3))
            for tri in rng.sample(triples, min(4, len(triples))):
                for e in rng.sample(pairs, min(5, len(pairs))):
                    if e in set(E):
                        continue
                    d1 = delta_ext(n, labs, e, *tri)
                    d2 = delta_direct(n, E, e, *tri)
                    trials2 += 1
                    if d1 != d2:
                        bad2 += 1
                        print("MISMATCH Delta", n, E, tri, e, d1, d2)
    print(f"== Delta 对撞: {trials2} 例, 失配 {bad2} ==")
    # (iv) 终端重合
    print("== 终端重合抽查 ==")
    E = [(0, 1), (1, 2), (2, 3)]
    for tri in [(0, 0, 1), (0, 1, 1), (0, 0, 0), (0, 1, 2)]:
        print("  tri", tri, "S=", S_of(4, E, *tri))
    assert bad == 0 and bad2 == 0
    print("SELFTEST OK")


if __name__ == "__main__":
    _selftest()
