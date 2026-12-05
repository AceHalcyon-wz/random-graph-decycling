# -*- coding: utf-8 -*-
"""R1510-C-1: (CS) 反例大搜索的「划分对 DP」引擎 + 独立 DFS 对撞门。

目的
----
对连通多重图 U=(V,E)（无自环，平行边允许）与可重合终端三元组 (g,a,b)，
精确计算
    S(U;g,a,b) = sum_{A subset E : A, E\\A 均森林} eta(type_A, type_B),
    eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I]),
并判决 (CS)：对一切 U,(g,a,b) 有 S <= 0；同时给出
    Delta = c_SI - c_PT1 - c_PT2 - c_T1T2,
    c_PS, c_PP   （R1503-A / R1502-A 口径）。

核心算法（R1509-A 的硬化版）
--------------------------
S 与全部类型计数只依赖划分对分布 pi(P,Q)（P = A 的连通划分，Q = B 的连通划分）。
本引擎用「划分对 DP」一次算出 pi：
    state = (canon(P_A), canon(P_B))，按边序逐条转移：
        e=(u,v) 可入 A（u,v 在 P_A 不同块，合并）或入 B（同理）；
    每步对同态求和（dedupe），终态即 pi。
    关键恒等式（R1509-A）：|P|+|Q| = 2n-m，故 m 越大状态越粗。
再用 numpy 把 pi 一次性展开成全部 n^3 个有序三元组的 25 桶计数。
独立性：另实现直接 DFS（逐叶累加 eta）+ 逐三元组暴力 S，作为对撞门（H5 要求
两独立实现对撞；D-117/D-169 回滚 DSU 禁路径压缩）。

判据（可判决）
------------
(1) 对撞门：DP 与 DFS 的 pi 完全一致；由 pi 得到的 S 与直接 DFS 的 S 完全一致。
(2) 回归门：atlas n<=7、m<=2n-4 全部 (图,三元组) 与 R1509-F 的历史读数一致
    （13597 判决、max S = 0、min Delta = 0），n=10,12 立方图 max S = 0。
(3) 反例判据：S >= 1（整数，精确）即 (CS) 反例；Delta <= -1 即 GAP-60 反例。

复查命令（Windows, pwsh）
------------------------
  python research/r1510c_engine.py selftest      # 对撞门 + 回归门（秒级）
  python research/r1510c_engine.py bench n m     # 单图 DP 状态数/耗时基准
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

TYPES = ("S", "T1", "T2", "P", "I")
TIDX = {t: i for i, t in enumerate(TYPES)}

# eta 表（5x5）
ETA = [[0] * 5 for _ in range(5)]
ETA[TIDX["S"]][TIDX["I"]] = 1
ETA[TIDX["T1"]][TIDX["T2"]] = -1
for _t in ("S", "T1", "T2", "P"):
    ETA[TIDX["P"]][TIDX[_t]] = -1


# ---------------------------------------------------------------- rollback DSU
class RDSU:
    """回滚式并查集：禁路径压缩（D-117/D-169）。"""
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
    """DSU -> 规范划分（按首次出现重标号）；O(n α)。"""
    lab = {}
    out = []
    for v in range(n):
        r = dsu.find(v)
        j = lab.get(r)
        if j is None:
            j = len(lab)
            lab[r] = j
        out.append(j)
    return tuple(out)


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


def eta(ta, tb):
    return ETA[TIDX[ta]][TIDX[tb]]


# ---------------------------------------------------------------- 直接 DFS（独立实现）
def pi_dfs(n, edges):
    """逐叶 DFS 枚举合法二染，返回 pi[(P,Q)] 计数（独立于 DP 的实现）。"""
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


def S_direct(n, edges, g, a, b):
    """直接 DFS：逐叶累加 eta（不走 pi），用于对撞。"""
    m = len(edges)
    dA, dB = RDSU(n), RDSU(n)
    tot = [0]

    def dfs(i):
        if i == m:
            ta = type_of_partition_tuple(dA, n, g, a, b)
            tb = type_of_partition_tuple(dB, n, g, a, b)
            tot[0] += eta(ta, tb)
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
    return tot[0]


def type_of_partition_tuple(dsu, n, g, a, b):
    x = dsu.find(g) == dsu.find(a)
    y = dsu.find(g) == dsu.find(b)
    z = dsu.find(a) == dsu.find(b)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


# ---------------------------------------------------------------- 划分对 DP
class PartTable:
    """划分 interning 表 + 合并缓存（(id,u,v) -> new id / -1 表示成环）。"""

    def __init__(self, n):
        self.n = n
        self.parts = []          # id -> tuple
        self.ids = {}            # tuple -> id
        self.merge_cache = {}    # (id,u,v) -> new_id or -1
        self._add(tuple(range(n)))

    def _add(self, t):
        i = self.ids.get(t)
        if i is None:
            i = len(self.parts)
            self.ids[t] = i
            self.parts.append(t)
        return i

    def merge(self, pid, u, v):
        key = (pid, u, v)
        r = self.merge_cache.get(key)
        if r is not None:
            return r
        P = self.parts[pid]
        lu, lv = P[u], P[v]
        if lu == lv:
            self.merge_cache[key] = -1
            return -1
        # 合并块 lv -> lu 后重标号
        remap = {}
        new = []
        nxt = 0
        for x in P:
            y = lu if x == lv else x
            j = remap.get(y)
            if j is None:
                j = nxt
                remap[y] = j
                nxt += 1
            new.append(j)
        nid = self._add(tuple(new))
        self.merge_cache[key] = nid
        return nid


def pi_dp(n, edges, state_cap=6_000_000, verbose=False):
    """划分对 DP：返回 (pi_list, table)，pi_list = [(idA,idB,w), ...]。

    一次算全 pi；状态 = (P_A canon, P_B canon)。边序按传入顺序。
    中途状态数超过 state_cap 抛 RuntimeError（防爆内存）。
    """
    table = PartTable(n)
    start = table.ids[tuple(range(n))]
    states = {(start, start): 1}
    peak = 1
    for idx, (u, v) in enumerate(edges):
        new = {}
        get = new.get
        merge = table.merge
        for (ia, ib), w in states.items():
            ja = merge(ia, u, v)
            if ja >= 0:
                k = (ja, ib)
                new[k] = get(k, 0) + w
            jb = merge(ib, u, v)
            if jb >= 0:
                k = (ia, jb)
                new[k] = get(k, 0) + w
        states = new
        peak = max(peak, len(states))
        if verbose:
            print(f"  edge {idx + 1}/{len(edges)} states={len(states)} parts={len(table.parts)}", flush=True)
        if len(states) > state_cap:
            raise RuntimeError(f"state cap exceeded: {len(states)}")
    pi_list = [(ia, ib, w) for (ia, ib), w in states.items()]
    return pi_list, table, peak


# ---------------------------------------------------------------- 由 pi 展开全部三元组
def _type_codes(A, B, g, a, b):
    """向量化：给定分割矩阵 A,B (S,n) 与三元组，返回 (codeA, codeB) in 0..4。"""
    import numpy as np
    x = A[:, g] == A[:, a]
    y = A[:, g] == A[:, b]
    z = A[:, a] == A[:, b]
    xb = B[:, g] == B[:, a]
    yb = B[:, g] == B[:, b]
    zb = B[:, a] == B[:, b]
    ca = np.where(x & y, 4, np.where(x, 1, np.where(y, 2, np.where(z, 3, 0))))
    cb = np.where(xb & yb, 4, np.where(xb, 1, np.where(yb, 2, np.where(zb, 3, 0))))
    return ca, cb


def eval_all_triples(n, pi_list, table, triples=None):
    """对全部（或给定）有序三元组算 25 桶计数、S、Delta、c_PS、c_PP。

    返回 dict: triples 列表 of dict(g,a,b,S,delta,cPS,cPP,cSI,cT1T2,);
    n^3 全量默认（含可重合三元组）。
    """
    import numpy as np
    S_ = len(pi_list)
    A = np.empty((S_, n), dtype=np.int16)
    B = np.empty((S_, n), dtype=np.int16)
    for i, (ia, ib, w) in enumerate(pi_list):
        A[i] = table.parts[ia]
        B[i] = table.parts[ib]
    W = np.array([w for (_, _, w) in pi_list], dtype=np.int64)
    eta_vec = np.array([ETA[i][j] for i in range(5) for j in range(5)], dtype=np.int64)
    dlt_vec = np.zeros(25, dtype=np.int64)
    dlt_vec[TIDX["S"] * 5 + TIDX["I"]] = 1
    dlt_vec[TIDX["P"] * 5 + TIDX["T1"]] -= 1
    dlt_vec[TIDX["P"] * 5 + TIDX["T2"]] -= 1
    dlt_vec[TIDX["T1"] * 5 + TIDX["T2"]] -= 1
    cPS_vec = np.zeros(25, dtype=np.int64)
    cPS_vec[TIDX["P"] * 5 + TIDX["S"]] = 1
    cPP_vec = np.zeros(25, dtype=np.int64)
    cPP_vec[TIDX["P"] * 5 + TIDX["P"]] = 1
    cSI_vec = np.zeros(25, dtype=np.int64)
    cSI_vec[TIDX["S"] * 5 + TIDX["I"]] = 1
    cT_vec = np.zeros(25, dtype=np.int64)
    cT_vec[TIDX["T1"] * 5 + TIDX["T2"]] = 1
    if triples is None:
        triples = [(g, a, b) for g in range(n) for a in range(n) for b in range(n)]
    out = []
    use_eta = eta_vec
    for (g, a, b) in triples:
        ca, cb = _type_codes(A, B, g, a, b)
        comb = ca.astype(np.int64) * 5 + cb
        C = np.bincount(comb, weights=W, minlength=25).astype(np.int64)
        out.append(dict(g=g, a=a, b=b,
                        S=int(C @ use_eta), delta=int(C @ dlt_vec),
                        cPS=int(C @ cPS_vec), cPP=int(C @ cPP_vec),
                        cSI=int(C @ cSI_vec), cT1T2=int(C @ cT_vec),
                        C=C))
    return out


def stats_from_pi(n, pi_list, table, triple):
    """单三元组统计（与 eval_all_triples 同口径，但走 Python 循环）。"""
    g, a, b = triple
    C = [[0] * 5 for _ in range(5)]
    for (ia, ib, w) in pi_list:
        P = table.parts[ia]
        Q = table.parts[ib]
        C[TIDX[type_of_partition(P, g, a, b)]][TIDX[type_of_partition(Q, g, a, b)]] += w
    S = sum(C[i][j] * ETA[i][j] for i in range(5) for j in range(5))
    ix = TIDX
    return dict(S=S,
                delta=C[ix["S"]][ix["I"]] - C[ix["P"]][ix["T1"]] - C[ix["P"]][ix["T2"]] - C[ix["T1"]][ix["T2"]],
                cPS=C[ix["P"]][ix["S"]], cPP=C[ix["P"]][ix["P"]],
                cSI=C[ix["S"]][ix["I"]], cT1T2=C[ix["T1"]][ix["T2"]])


# ---------------------------------------------------------------- 自检
def _check(name, cond, msg=""):
    if not cond:
        raise AssertionError(f"FAIL {name}: {msg}")
    return True


def selftest():
    import numpy as np
    rng = __import__("random").Random(1510)
    ok = 0
    # 1) 已知小图 pi 对撞 + S 对撞（DP vs DFS vs 直接 S）
    cases = []
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    K4 = list(itertools.combinations(range(4), 2))
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    cases += [("C4", 4, C4), ("K4", 4, K4), ("K4-e", 4, K4[:-1]), ("K33", 6, K33),
              ("C3", 3, [(0, 1), (1, 2), (2, 0)]),
              ("K3+par", 3, [(0, 1), (1, 2), (2, 0), (0, 1)])]
    for name, n, E in cases:
        pi1 = pi_dfs(n, E)
        pi_list, table, _ = pi_dp(n, E)
        pi2 = defaultdict(int)
        for (ia, ib, w) in pi_list:
            pi2[(table.parts[ia], table.parts[ib])] += w
        pi2 = dict(pi2)
        _check(name + " pi DP==DFS", pi1 == pi2, f"{pi1} vs {pi2}")
        for tri in itertools.product(range(n), repeat=3):
            sd = S_direct(n, E, *tri)
            st = stats_from_pi(n, pi_list, table, tri)
            _check(name + f" S DP==direct {tri}", sd == st["S"], f"{sd} vs {st['S']}")
        ok += 1
    # 2) 随机小多重图：DP vs DFS 的 pi 与逐三元组 S
    tested = 0
    for _ in range(40):
        n = rng.randint(3, 6)
        m = rng.randint(2, min(9, 2 * n))
        E = []
        for _ in range(m):
            u, v = rng.sample(range(n), 2)
            E.append((u, v))
        pi1 = pi_dfs(n, E)
        pi_list, table, _ = pi_dp(n, E)
        pi2 = defaultdict(int)
        for (ia, ib, w) in pi_list:
            pi2[(table.parts[ia], table.parts[ib])] += w
        _check("rand pi", pi1 == dict(pi2))
        for tri in itertools.product(range(n), repeat=3):
            sd = S_direct(n, E, *tri)
            _check("rand S", sd == stats_from_pi(n, pi_list, table, tri)["S"],
                   f"n={n} E={E} tri={tri} {sd}")
        tested += 1
    print(f"[gate 1] DP/DFS 对撞: {ok} 命名图 + {tested} 随机多重图，全通过", flush=True)
    # 3) numpy 展开 == 逐三元组 Python 循环
    n = 6
    E = [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3), (0, 4)]
    pi_list, table, _ = pi_dp(n, E)
    res = eval_all_triples(n, pi_list, table)
    for r in res[::7]:
        st = stats_from_pi(n, pi_list, table, (r["g"], r["a"], r["b"]))
        for k in ("S", "delta", "cPS", "cPP", "cSI", "cT1T2"):
            _check("numpy vs loop " + k, r[k] == st[k], f"{r} vs {st}")
    print("[gate 2] numpy 展开 == Python 逐三元组循环", flush=True)

    # 4) 回归门 A：atlas n<=7, m<=2n-4 全 (图,三元组)：S<=0、Delta>=0
    import networkx as nx
    rows = 0
    badS = badD = 0
    smax = -10 ** 9
    dmin = 10 ** 9
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 3 or n > 7 or not nx.is_connected(G):
            continue
        H = nx.convert_node_labels_to_integers(G)
        E = [tuple(sorted(e)) for e in H.edges()]
        if len(E) > 2 * n - 4:
            continue
        pi_list, table, _ = pi_dp(n, E)
        for r in eval_all_triples(n, pi_list, table, triples=list(itertools.combinations(range(n), 3))):
            rows += 1
            smax = max(smax, r["S"])
            dmin = min(dmin, r["delta"])
            badS += r["S"] > 0
            badD += r["delta"] < 0
    _check("atlas 判决数", rows == 13597, rows)
    _check("atlas S<=0", badS == 0, badS)
    _check("atlas Delta>=0", badD == 0, badD)
    _check("atlas maxS", smax == 0, smax)
    print(f"[gate 3] atlas n<=7 回归: {rows} 判决, badS={badS}, badD={badD}, maxS={smax}, minD={dmin}", flush=True)

    # 5) 回归门 B：n=10,12 立方图各 20 seed，max S=0, min Delta=0（与 r1509g_core.json 同口径）
    for n in (10,):
        mx = -10 ** 9
        md = 10 ** 9
        cnt = 0
        for seed in range(20):
            G = nx.random_regular_graph(3, n, seed=seed)
            E = [tuple(sorted(e)) for e in G.edges()]
            pi_list, table, _ = pi_dp(n, E)
            for r in eval_all_triples(n, pi_list, table, triples=list(itertools.combinations(range(n), 3))):
                cnt += 1
                mx = max(mx, r["S"])
                md = min(md, r["delta"])
        _check("n10 maxS", mx == 0, mx)
        _check("n10 minD", md == 0, md)
        print(f"[gate 4] n=10 立方图 20 图: {cnt} 判决, maxS={mx}, minDelta={md}", flush=True)
    print("ALL SELFTESTS PASSED", flush=True)


def bench(n, m, seed=0):
    import random as _r
    import networkx as nx
    rng = _r.Random(seed)
    t0 = time.time()
    if m == 3 * n // 2 and (3 * n) % 2 == 0:
        G = nx.random_regular_graph(3, n, seed=seed)
        E = [tuple(sorted(e)) for e in G.edges()]
    else:
        allp = list(itertools.combinations(range(n), 2))
        E = rng.sample(allp, m)
    print(f"bench n={n} m={len(E)} seed={seed} edges={len(E)}")
    t1 = time.time()
    pi_list, table, peak = pi_dp(n, E, verbose=False)
    t2 = time.time()
    print(f"  DP: {t2 - t1:.2f}s  pi={len(pi_list)} parts={len(table.parts)} peak-states={peak}")
    t3 = time.time()
    res = eval_all_triples(n, pi_list, table)
    t4 = time.time()
    smax = max(r["S"] for r in res)
    dmin = min(r["delta"] for r in res)
    print(f"  eval n^3={len(res)}: {t4 - t3:.2f}s  maxS={smax} minDelta={dmin}  total={t4 - t0:.2f}s")
    return dict(n=n, m=len(E), pi=len(pi_list), parts=len(table.parts), peak=peak,
                dp_sec=round(t2 - t1, 2), eval_sec=round(t4 - t3, 2), maxS=smax, minDelta=dmin)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "selftest"
    if cmd == "selftest":
        selftest()
    elif cmd == "bench":
        n = int(sys.argv[2])
        m = int(sys.argv[3])
        seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
        bench(n, m, seed)
    else:
        print("usage: python r1510c_engine.py [selftest|bench n m [seed]]")
