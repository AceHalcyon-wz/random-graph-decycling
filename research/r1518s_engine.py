# -*- coding: utf-8 -*-
"""R1518s: (CS) 反例大搜索的独立引擎（scanner-r1518 自写，禁 import lead 的 r1517*/r1518*）。

定义（与 lead 任务书一致）
--------------------------
U=(V,E) 无自环多重图（平行边 = 有标号边，可各属一色）；终端 g,a,b 互异。
合法二染：E=A⊔B，A、B 均为森林。
tA/tB ∈ {S,T1,T2,P,I} 为 {g,a,b} 在 A/B 森林中的连通划分：
    S = 三分，T1 = {g,a} 同块，T2 = {g,b} 同块，P = {a,b} 同块，I = 全连通。
eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I])。
S(U;g,a,b) = sum_{合法二染} eta(tA,tB)（逐染色显式求和，这是定义式）。
25 桶 c_XY = #合法二染且 (tA,tB)=(X,Y)（有序）。
    Delta := c_SI - c_T1T2 - c_PT1 - c_PT2
    S     = Delta - c_PS - c_PP          （由 eta 表展开，恒等）
任务书判据：S<=0；Delta>=0；Delta<=c_PS。

三个独立实现
------------
E1（主引擎）：逐边 DFS + 回滚式 DSU（禁路径压缩，D-117/D-169），叶子处直接读 DSU 得
    连通划分；剪枝 = 只有两端点当前异块才可入该色。叶子显式累加 eta（同时给出 25 桶）。
    支持按划分对去重（(P_A,P_B) 计数），大 m 时把叶子数压到状态数。
E2（暴力对撞）：全 2^m 位掩码枚举；森林判据不用 DSU，而用「BFS 连通分量数 c 满足
    |A| = n - c」这一独立充要条件；连通划分也用 BFS 首次标号（与 DSU 完全无关）。
E3（划分对 DP）：逐边对 (P_A,P_B) 状态做合并转移 + 同态求和（pi 计数），最后用 numpy
    统一展开 25 桶。算法路径与 E1/E2 不同，用于大 m 对撞。

数值都是整数精确（numpy int64 / Python int），无浮点判零。
"""
from __future__ import annotations

import itertools

import numpy as np

TYPES = ("S", "T1", "T2", "P", "I")
TIDX = {t: i for i, t in enumerate(TYPES)}


# ---------------------------------------------------------------- 基础 DSU
class DSU:
    """带路径压缩的并查集（用于从 mask 重建划分、对照用）。"""

    __slots__ = ("n", "p", "sz")

    def __init__(self, n):
        self.n = n
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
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
        return True


class RDSU:
    """回滚式并查集，禁路径压缩（D-117/D-169）。"""

    __slots__ = ("n", "p", "sz", "hist")

    def __init__(self, n):
        self.n = n
        self.p = list(range(n))
        self.sz = [1] * n
        self.hist = []

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, a, b):
        """若 a,b 已连通返回 False（成环，不可加），否则合并返回 True。"""
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] > self.sz[rb]:
            ra, rb = rb, ra
        self.p[ra] = rb
        self.sz[rb] += self.sz[ra]
        self.hist.append((ra, rb))
        return True

    def snap(self):
        return len(self.hist)

    def roll(self, k):
        p, sz = self.p, self.sz
        while len(self.hist) > k:
            ra, rb = self.hist.pop()
            sz[rb] -= sz[ra]
            p[ra] = ra


def canon_partition(n, dsu):
    """DSU -> 规范划分（按顶点序首现重标号），返回 tuple[int]。"""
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


def pack_partition(P):
    """划分 tuple -> 整数（每标签 4 bit；n<=12 够用）。"""
    x = 0
    for i, l in enumerate(P):
        x |= int(l) << (4 * i)
    return x


def merge_partition(P, u, v):
    """把 u,v 所在块合并（P 为规范划分 tuple）；要求 P[u]!=P[v]。"""
    lu, lv = P[u], P[v]
    lab = {}
    out = []
    for x in P:
        if x == lv:
            x = lu
        j = lab.get(x)
        if j is None:
            j = len(lab)
            lab[x] = j
        out.append(j)
    return tuple(out)


# ---------------------------------------------------------------- 类型 / eta
def type_matrix(P, triples):
    """P:(S,n) int 划分矩阵；triples:(T,3)。返回 (S,T) int8 类型编号。"""
    g = triples[:, 0]
    a = triples[:, 1]
    b = triples[:, 2]
    Pg = P[:, g]
    Pa = P[:, a]
    Pb = P[:, b]
    eq1 = Pg == Pa      # g~a
    eq2 = Pg == Pb      # g~b
    eq3 = Pa == Pb      # a~b
    t = np.zeros(Pg.shape, dtype=np.int8)          # 默认 S=0
    t[eq1 & ~eq2] = 1                              # T1
    t[~eq1 & eq2] = 2                              # T2
    t[~eq1 & ~eq2 & eq3] = 3                       # P
    t[eq1 & eq2] = 4                               # I（优先，故最后写）
    return t


def eta_of(tA, tB):
    """标量 eta。"""
    if tA == 0 and tB == 4:
        return 1
    if tA == 1 and tB == 2:
        return -1
    if tA == 3 and tB != 4:
        return -1
    return 0


ETA_WEIGHT = np.zeros((5, 5), dtype=np.int64)
ETA_WEIGHT[0, 4] = 1
ETA_WEIGHT[1, 2] = -1
ETA_WEIGHT[3, 0] = -1
ETA_WEIGHT[3, 1] = -1
ETA_WEIGHT[3, 2] = -1
ETA_WEIGHT[3, 3] = -1
# 注意 ETA_WEIGHT[3,4] = 0，即 eta(P,I)=0。


def is_zero(S, buck):
    return (not np.any(S)) and (not np.any(buck))


# ---------------------------------------------------------------- E1: DFS 枚举
def enumerate_valid(n, edges, want_masks=True, dedupe=True, collect_packs=False):
    """E1：DFS + 回滚 DSU 枚举全部合法二染。

    返回 dict(masks=[...]（want_masks 时）, dist={(packA,packB): weight},
              packs=[(packA,packB),...]（collect_packs 时，与 masks 逐项对齐）,
              nvalid=叶子数, nodes=搜索树节点数)。
    """
    m = len(edges)
    if m > 2 * (n - 1):
        return dict(masks=[], dist={}, packs=[], nvalid=0, nodes=0)
    dA = RDSU(n)
    dB = RDSU(n)
    masks = []
    packs = []
    dist = {}
    cnt = {"nvalid": 0, "nodes": 0}

    def dfs(i, mask):
        cnt["nodes"] += 1
        if i == m:
            cnt["nvalid"] += 1
            if want_masks:
                masks.append(mask)
            if dedupe or collect_packs:
                pa = canon_partition(n, dA)
                pb = canon_partition(n, dB)
                pk = (pack_partition(pa), pack_partition(pb))
                if collect_packs:
                    packs.append(pk)
                if dedupe:
                    dist[pk] = dist.get(pk, 0) + 1
            return
        u, v = edges[i]
        sA = dA.snap()
        if dA.union(u, v):
            dfs(i + 1, mask | (1 << i))
        dA.roll(sA)
        sB = dB.snap()
        if dB.union(u, v):
            dfs(i + 1, mask)
        dB.roll(sB)

    dfs(0, 0)
    return dict(masks=masks, dist=dist, packs=packs, nvalid=cnt["nvalid"],
                nodes=cnt["nodes"])


def sweep_from_dist(n, triples, dist):
    """由 {(packA,packB): w} 用 numpy 展开 S(T,) 与 25 桶 (T,25)。"""
    ntr = triples.shape[0]
    if not dist:
        return np.zeros(ntr, dtype=np.int64), np.zeros((ntr, 25), dtype=np.int64)
    keys = list(dist.keys())
    w = np.fromiter((dist[k] for k in keys), dtype=np.int64, count=len(keys))
    PA = np.empty((len(keys), n), dtype=np.int16)
    PB = np.empty((len(keys), n), dtype=np.int16)
    for i, (ka, kb) in enumerate(keys):
        for v in range(n):
            PA[i, v] = (ka >> (4 * v)) & 15
            PB[i, v] = (kb >> (4 * v)) & 15
    return sweep_from_partitions(triples, PA, PB, w)


def sweep_from_partitions(triples, PA, PB, w):
    ntr = triples.shape[0]
    S = np.zeros(ntr, dtype=np.int64)
    buck = np.zeros((ntr, 25), dtype=np.int64)
    nst = len(w)
    if nst == 0:
        return S, buck
    chunk = max(1, min(nst, 4_000_000 // max(1, ntr)))
    tri_idx = np.arange(ntr, dtype=np.int64)[None, :]
    for s in range(0, nst, chunk):
        pa = PA[s:s + chunk]
        pb = PB[s:s + chunk]
        ww = w[s:s + chunk]
        ta = type_matrix(pa, triples)
        tb = type_matrix(pb, triples)
        e = ((ta == 0) & (tb == 4)).astype(np.int64)
        e -= ((ta == 1) & (tb == 2))
        e -= ((ta == 3) & (tb != 4))
        S += (e * ww[:, None]).sum(axis=0)
        idx = ta.astype(np.int64) * 5 + tb.astype(np.int64)
        flat = (tri_idx * 25 + idx).ravel()
        wb = np.broadcast_to(ww[:, None], idx.shape).ravel()
        buck += np.bincount(flat, weights=wb, minlength=ntr * 25).reshape(ntr, 25).astype(np.int64)
    return S, buck


def E1_instance(n, edges, triples, want_masks=False):
    """E1 全量：合法染的 mask 与划分对 -> S、25 桶。"""
    res = enumerate_valid(n, edges, want_masks=want_masks, dedupe=True)
    S, buck = sweep_from_dist(n, triples, res["dist"])
    out = dict(S=S, buck=buck, nvalid=res["nvalid"], nodes=res["nodes"],
               nstates=len(res["dist"]))
    if want_masks:
        out["masks"] = res["masks"]
    return out


def E1_explicit_eta(n, edges, g, a, b):
    """E1 显式按 eta 定义逐染色求和（不经过 25 桶），返回 (S, nvalid, buckets_dict)。

    这是「S 必须能显式验证 eta 定义」的直接实现：每个合法染色读 DSU 划分，
    求 tA/tB，查 eta 标量函数累加。
    """
    m = len(edges)
    dA = RDSU(n)
    dB = RDSU(n)
    acc = {"S": 0, "nvalid": 0}
    buckets = {}

    def dfs(i):
        if i == m:
            acc["nvalid"] += 1
            pa = canon_partition(n, dA)
            pb = canon_partition(n, dB)
            if pa[g] == pa[a] and pa[g] == pa[b]:
                ta = 4
            elif pa[g] == pa[a]:
                ta = 1
            elif pa[g] == pa[b]:
                ta = 2
            elif pa[a] == pa[b]:
                ta = 3
            else:
                ta = 0
            if pb[g] == pb[a] and pb[g] == pb[b]:
                tb = 4
            elif pb[g] == pb[a]:
                tb = 1
            elif pb[g] == pb[b]:
                tb = 2
            elif pb[a] == pb[b]:
                tb = 3
            else:
                tb = 0
            acc["S"] += eta_of(ta, tb)
            key = (ta, tb)
            buckets[key] = buckets.get(key, 0) + 1
            return
        u, v = edges[i]
        sA = dA.snap()
        if dA.union(u, v):
            dfs(i + 1)
        dA.roll(sA)
        sB = dB.snap()
        if dB.union(u, v):
            dfs(i + 1)
        dB.roll(sB)

    dfs(0)
    return acc["S"], acc["nvalid"], buckets


# ---------------------------------------------------------------- E2: 暴力位掩码
def forest_partition_bfs(n, edges, mask):
    """独立森林判据：BFS 求分量；森林 iff |A| == n - (#分量)。

    返回 (划分 tuple, |A|) 或 None（非森林）。完全不用 DSU。
    """
    adj = [[] for _ in range(n)]
    ec = 0
    i = 0
    mm = mask
    while mm:
        if mm & 1:
            u, v = edges[i]
            adj[u].append(v)
            adj[v].append(u)
            ec += 1
        mm >>= 1
        i += 1
    if ec > n - 1:
        return None
    lab = [-1] * n
    c = 0
    for s in range(n):
        if lab[s] == -1:
            lab[s] = c
            stack = [s]
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if lab[y] == -1:
                        lab[y] = c
                        stack.append(y)
            c += 1
    if ec != n - c:
        return None
    return tuple(lab), ec


def E2_instance(n, edges, triples, m_limit=14):
    """E2：全 2^m 位掩码 + BFS 森林判据 + 显式 eta 累加。

    仅在 m 较小时调用（对撞用）；返回 S、25 桶、nvalid。
    """
    m = len(edges)
    if m > m_limit:
        raise ValueError("E2 只用于小 m（%d > %d）" % (m, m_limit))
    ntr = triples.shape[0]
    S = np.zeros(ntr, dtype=np.int64)
    buck = np.zeros((ntr, 25), dtype=np.int64)
    nvalid = 0
    for mask in range(1 << m):
        ra = forest_partition_bfs(n, edges, mask)
        if ra is None:
            continue
        rb = forest_partition_bfs(n, edges, ((1 << m) - 1) ^ mask)
        if rb is None:
            continue
        nvalid += 1
        pa, _ = ra
        pb, _ = rb
        for t in range(ntr):
            g = int(triples[t, 0]); a = int(triples[t, 1]); b = int(triples[t, 2])
            if pa[g] == pa[a]:
                if pa[g] == pa[b]:
                    ta = 4
                else:
                    ta = 1
            elif pa[g] == pa[b]:
                ta = 2
            elif pa[a] == pa[b]:
                ta = 3
            else:
                ta = 0
            if pb[g] == pb[a]:
                if pb[g] == pb[b]:
                    tb = 4
                else:
                    tb = 1
            elif pb[g] == pb[b]:
                tb = 2
            elif pb[a] == pb[b]:
                tb = 3
            else:
                tb = 0
            S[t] += eta_of(ta, tb)
            buck[t, ta * 5 + tb] += 1
    return dict(S=S, buck=buck, nvalid=nvalid)


# ---------------------------------------------------------------- E3: 划分对 DP
def pi_dp(n, edges):
    """划分对 DP：state=(P_A,P_B) 规范划分 -> 计数。"""
    start = (tuple(range(n)), tuple(range(n)))
    cur = {start: 1}
    for (u, v) in edges:
        nxt = {}
        for (P, Q), c in cur.items():
            if P[u] != P[v]:
                P2 = merge_partition(P, u, v)
                k = (P2, Q)
                nxt[k] = nxt.get(k, 0) + c
            if Q[u] != Q[v]:
                Q2 = merge_partition(Q, u, v)
                k = (P, Q2)
                nxt[k] = nxt.get(k, 0) + c
        cur = nxt
        if not cur:
            break
    return cur


def E3_instance(n, edges, triples):
    """E3：pi DP -> S、25 桶。"""
    pi = pi_dp(n, edges)
    ntr = triples.shape[0]
    S = np.zeros(ntr, dtype=np.int64)
    buck = np.zeros((ntr, 25), dtype=np.int64)
    if not pi:
        return dict(S=S, buck=buck, nvalid=0, nstates=0)
    keys = list(pi.keys())
    w = np.fromiter((pi[k] for k in keys), dtype=np.int64, count=len(keys))
    PA = np.array([P for (P, Q) in keys], dtype=np.int16)
    PB = np.array([Q for (P, Q) in keys], dtype=np.int16)
    S, buck = sweep_from_partitions(triples, PA, PB, w)
    return dict(S=S, buck=buck, nvalid=int(w.sum()), nstates=len(keys))


# ---------------------------------------------------------------- 派生量
def derive(S, buck):
    """S 与 Delta 的关系式（整数精确校验）。"""
    c_SI = buck[:, 0 * 5 + 4]
    c_T1T2 = buck[:, 1 * 5 + 2]
    c_PT1 = buck[:, 3 * 5 + 1]
    c_PT2 = buck[:, 3 * 5 + 2]
    c_PS = buck[:, 3 * 5 + 0]
    c_PP = buck[:, 3 * 5 + 3]
    delta = c_SI - c_T1T2 - c_PT1 - c_PT2
    s2 = delta - c_PS - c_PP
    return dict(delta=delta, s_from_buckets=s2, c_SI=c_SI, c_T1T2=c_T1T2,
                c_PT1=c_PT1, c_PT2=c_PT2, c_PS=c_PS, c_PP=c_PP,
                identity_ok=bool(np.array_equal(S, s2)))


def all_triples(n):
    return np.array([(g, a, b) for g in range(n) for a in range(n) for b in range(n)
                     if g != a and a != b and g != b], dtype=np.int64)


# ---------------------------------------------------------------- 自测
def _selftest():
    print("[r1518s_engine] selftest ...")
    n = 3
    tri = all_triples(n)
    anchors = [
        ("P3 路径 0-1-2，终端(0,1,2)", 3, [(0, 1), (1, 2)]),
        ("K3 三角，终端(0,1,2)", 3, [(0, 1), (1, 2), (0, 2)]),
        ("星 K1,3 中心 3，终端(0,1,2)", 4, [(0, 3), (1, 3), (2, 3)]),
        ("单边 0-1（g-a 边），终端(0,1,2)", 3, [(0, 1)]),
        ("两平行边 0-1，终端(0,1,2)", 3, [(0, 1), (0, 1)]),
    ]
    for name, nn, edges in anchors:
        tri2 = all_triples(nn)
        r1 = E1_instance(nn, edges, tri2)
        r2 = E2_instance(nn, edges, tri2)
        r3 = E3_instance(nn, edges, tri2)
        assert np.array_equal(r1["S"], r2["S"]), name
        assert np.array_equal(r1["buck"], r2["buck"]), name
        assert np.array_equal(r1["S"], r3["S"]), name
        assert np.array_equal(r1["buck"], r3["buck"]), name
        g, a, b = (0, 1, 2) if nn > 3 else (0, 1, 2)
        idx = int(np.where((tri2[:, 0] == g) & (tri2[:, 1] == a) & (tri2[:, 2] == b))[0][0])
        s_exp, nv, bd = E1_explicit_eta(nn, edges, g, a, b)
        assert s_exp == int(r1["S"][idx]), name
        assert sum(bd.values()) == nv
        print("  %-28s nvalid=%d S(g,a,b)=%d nodes=%d" %
              (name, r1["nvalid"], int(r1["S"][idx]), r1["nodes"]))
        assert r1["nvalid"] == r2["nvalid"] == r3["nvalid"], name
    # 手算锚点：P3 上 g=0,a=1,b=2 -> S=0；K3 -> 0；星 -> 0；单边(0-1 是 g-a 边) -> 0
    print("[r1518s_engine] selftest PASS")


if __name__ == "__main__":
    _selftest()