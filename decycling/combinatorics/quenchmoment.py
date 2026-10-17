# -*- coding: utf-8 -*-
"""淬火二阶矩的精确机器 (第 15 轮; F2/P1b 路线的地基).

## 目标
第 11 轮证明**退火**二阶矩在 alpha_2m^0(c) 处被近恒同对压垮 (c=3: 0.8301,
c=8: 0.6048), 而第 14/15 轮定理 G 的一阶矩阈值 alpha_d 更高 (c=3: 0.8701).
开放问题: **淬火** (固定典型度剖面 d_typ) 的

    kappa = lim (1/n) ln [ E[X^2|d] / E[X|d]^2 ]

在 alpha < alpha_d 时是否为 0. 若 = 0, 则 Paley-Zygmund 给出 whp 存在
size = alpha*n 的诱导森林, 与定理 G 的下界合拢 =>
**P1b: phi/n -> 1 - alpha_d(c)**.

## 新结果 (第 15 轮)
**(1) 双集残差匹配计数 R_2 (第 13 轮单集 R 的推广).**
固定一对 (S,T). 记 A = S∩T, B = S\\T, C = T\\S, D = 其余顶点; 设
E_0 = F_S ∪ F_T (边集并; AA 边只算一次 —— G[S] 与 G[T] 同为森林, 故 E_0
是简单图). 自由 stub 数

    a  = sum_{v in A} (d_v - g_v),      g_v = deg_S v + deg_T v - deg_A v,
    bb = sum_{v in B} (d_v - deg_S v),  cc = sum_{v in C} (d_v - deg_T v),
    O  = 2m - sum_{v in A∪B∪C} d_v.

残余匹配必须避开"双端在 S"与"双端在 T"的对. 允许的搭配: A-自由×D,
B-自由×D, C-自由×D, **B-自由×C-自由** (B-C 边不在 G[S] 也不在 G[T] 内),
D×D. 令 p = B-C 配对数, N = a+bb+cc, 则

    R_2 = sum_p C(bb,p) C(cc,p) p! · C(O, N-2p)(N-2p)! · (O-N+2p-1)!!
          / (2m-1)!!

退化检验: C = ∅ 时只剩 p = 0, 且 N = D_S-2j, O = 2m-D_S, 逐位还原第 13 轮
的 R(D_S, j) (自检 test_quenchmoment_R2_reduces_to_R1).

**(2) 精确双森林求和.** P(G[S], G[T] 皆为森林 | d) =
sum_{F_S, F_T 相容} prod_v (d_v)_{g_v} · R_2, 相容 = F_S|_A = F_T|_A.
自检 test_quenchmoment_P_both_diagonal 钉死 S = T 的退化: 此时事件退化为
"G[S] 为森林", 且 R_2 退化为 R, 故 P_both(d,S,S) 必须精确等于第 13 轮
formula_forest_prob 的单集概率.

**(3) 结构分解 (下一轮解析化的关键简化).**
F_A := F_S|_A = F_T|_A 是 A 上的森林. 把 F_A 的每个分量缩成一个超节点后,
商 S-森林与商 T-森林**边不相交** (F_A 的边已被缩掉), 只共享超节点. 重量

    prod_{v in A} (d_v)_{g_v}
        = prod_{v in A} (d_v)_{deg_A v} · (e_v)_{i_v + j_v},
    e_v = d_v - deg_A v,  i_v/j_v = v 向 B / C 的连边数.

因 (e)_{i+j} <= (e)_i (e)_j, 得到可分解的上界 —— 淬火二阶矩的第一个可算
上界由此得到 (第 16 轮).

## 能力边界 (诚实)
本模块是**精确有限 n** 机器: 结构求和走 Prüfer 森林枚举, 规模受
"k 个标号点的森林数" 限制 (k=6: 2932, k=7: 36913, k=8: 561948), 故
n <= 10 量级. 这远小于指数率显现所需的 n (c=3 处 E[X] = e^{0.05 n} 在
n=30 时才 ~4.5), 因此**本机器不能判定 kappa 的渐近值**; 它的用途是
(i) 钉死 R_2 与双森林公式; (ii) 作为未来解析渐近公式的有限 n 仲裁器.
"""
import heapq
import itertools
from math import exp, lgamma, log

import numpy as np

__all__ = ["log_dfact", "log_binom", "falling", "log_R1", "log_R2",
           "iter_forests", "forests_by_restriction", "P_both",
           "E_X_quenched", "E_X2_by_overlap"]


def log_dfact(even_n):
    """ln((even_n - 1)!!); 0 -> 0."""
    if even_n < 0:
        raise ValueError
    if even_n == 0:
        return 0.0
    h = even_n // 2
    return lgamma(even_n + 1) - lgamma(h + 1) - h * log(2.0)


def log_binom(nn, kk):
    if kk < 0 or kk > nn:
        return -np.inf
    return lgamma(nn + 1) - lgamma(kk + 1) - lgamma(nn - kk + 1)


def falling(d, g):
    """下降阶乘 (d)_g (浮点, 精确于小整数)."""
    if g < 0 or g > d:
        return 0.0
    return exp(lgamma(d + 1) - lgamma(d - g + 1))


# ---------------------------------------------------------------------------
# (1) 残差匹配计数
# ---------------------------------------------------------------------------

def log_R1(D_S, j, two_m):
    """第 13 轮的单集计数: C(2m-D_S, D_S-2j)(D_S-2j)!(2m-2D_S+2j-1)!!/(2m-1)!!."""
    r = D_S - 2 * j
    rest = two_m - 2 * D_S + 2 * j
    if r < 0 or r > two_m - D_S or rest < 0:
        return -np.inf
    return (log_binom(two_m - D_S, r) + lgamma(r + 1) + log_dfact(rest)
            - log_dfact(two_m))


def log_R2(a, bb, cc, O, two_m):
    """双集残差匹配计数 (见模块 docstring). 参数均为整数."""
    N = a + bb + cc
    terms = []
    for p in range(min(bb, cc) + 1):
        need = N - 2 * p
        rest = O - N + 2 * p
        if need < 0 or need > O or rest < 0:
            continue
        terms.append(log_binom(bb, p) + log_binom(cc, p) + lgamma(p + 1)
                     + log_binom(O, need) + lgamma(need + 1)
                     + log_dfact(rest) - log_dfact(two_m))
    if not terms:
        return -np.inf
    arr = np.asarray(terms, dtype=float)
    mx = arr.max()
    return float(mx + log(np.exp(arr - mx).sum()))


# ---------------------------------------------------------------------------
# (2) 森林枚举 (Prüfer + 集合分拆)
# ---------------------------------------------------------------------------

def _prufer_trees(s):
    """s 个标号点的全体树的边集 (顶点 0..s-1). s=1 -> 空边集."""
    if s == 1:
        yield frozenset()
        return
    for seq in itertools.product(range(s), repeat=s - 2):
        deg = [1] * s
        for x in seq:
            deg[x] += 1
        leaves = [i for i in range(s) if deg[i] == 1]
        heapq.heapify(leaves)
        edges = []
        ok = True
        for x in seq:
            if not leaves:
                ok = False
                break
            leaf = heapq.heappop(leaves)
            edges.append((leaf, x))
            deg[x] -= 1
            if deg[x] == 1:
                heapq.heappush(leaves, x)
        if not ok or len(leaves) != 2:
            continue
        u = heapq.heappop(leaves)
        v = heapq.heappop(leaves)
        edges.append((u, v))
        yield frozenset(frozenset(e) for e in edges)


def _set_partitions(items):
    """集合分拆 (restricted growth strings), 每个分拆恰好一次."""
    n = len(items)
    if n == 0:
        yield []
        return
    code = [0] * n
    while True:
        blocks = {}
        for i, k in enumerate(code):
            blocks.setdefault(k, []).append(items[i])
        yield [tuple(b) for b in blocks.values()]
        i = n - 1
        while i > 0 and code[i] > max(code[:i]):
            i -= 1
        if i == 0:
            return
        code[i] += 1
        for j in range(i + 1, n):
            code[j] = 0


def iter_forests(V):
    """V 上全体生成森林: 产生 (边集 frozenset, 度 dict).

    森林数序列 (n=1..6): 1, 2, 7, 38, 291, 2932 —— 自检钉死.
    """
    for part in _set_partitions(list(V)):
        blocks = [list(b) for b in part]
        tree_lists = []
        for b in blocks:
            if len(b) == 1:
                tree_lists.append([frozenset()])
            else:
                tree_lists.append([frozenset(frozenset((b[u], b[v]))
                                              for u, v in t)
                                   for t in _prufer_trees(len(b))])
        for combo in itertools.product(*tree_lists):
            edges = frozenset().union(*combo) if combo else frozenset()
            deg = {v: 0 for v in V}
            for e in edges:
                u, v = tuple(e)
                deg[u] += 1
                deg[v] += 1
            yield edges, deg


def forests_by_restriction(V, A):
    """{F|_A 的边集: [(森林边集, 度 dict), ...]}.

    V: 顶点序列; A: V 的子集 (frozenset 或 set). 用于按公共 F_A 分桶,
    把 O(|森林(S)| * |森林(T)|) 的配对降到 O(sum_A |森林(S)| * |桶|).
    """
    out = {}
    for edges, deg in iter_forests(V):
        key = frozenset(e for e in edges if e <= A)
        out.setdefault(key, []).append((edges, deg))
    return out


# ---------------------------------------------------------------------------
# (3) 精确概率与矩
# ---------------------------------------------------------------------------

def P_both(d, S, T):
    """P(G[S] 与 G[T] 皆为森林 | 度序列 d), CM 均匀配对口径 (精确)."""
    S, T = set(S), set(T)
    A, B, C = S & T, S - T, T - S
    two_m = sum(d)
    O = two_m - sum(d[v] for v in (A | B | C))
    if not S or not T:
        return 0.0
    Asf = frozenset(A)
    grpT = forests_by_restriction(tuple(sorted(T)), Asf)
    total = 0.0
    for edges_S, degS in iter_forests(tuple(sorted(S))):
        key = frozenset(e for e in edges_S if e <= Asf)
        for edges_T, degT in grpT.get(key, ()):
            w, usedA = 1.0, 0
            for v in A:
                g = degS[v] + degT[v] - sum(1 for e in edges_S
                                            if v in e and e <= Asf)
                if g > d[v]:
                    w = 0.0
                    break
                w *= falling(d[v], g)
                usedA += g
            if w == 0.0:
                continue
            usedB = 0
            for v in B:
                if degS[v] > d[v]:
                    w = 0.0
                    break
                w *= falling(d[v], degS[v])
                usedB += degS[v]
            if w == 0.0:
                continue
            usedC = 0
            for v in C:
                if degT[v] > d[v]:
                    w = 0.0
                    break
                w *= falling(d[v], degT[v])
                usedC += degT[v]
            if w == 0.0:
                continue
            lr = log_R2(sum(d[v] for v in A) - usedA,
                        sum(d[v] for v in B) - usedB,
                        sum(d[v] for v in C) - usedC, O, two_m)
            if lr == -np.inf:
                continue
            total += w * exp(lr)
    return total


def E_X_quenched(d, k):
    """E[X_k | d] (Prüfer 森林枚举口径; 与第 13 轮的类归并 EGF 口径互为
    独立实现, 自检交叉验证到 1e-14)."""
    n = len(d)
    two_m = sum(d)
    tot = 0.0
    for S in itertools.combinations(range(n), k):
        D_S = sum(d[v] for v in S)
        for edges, deg in iter_forests(S):
            w = 1.0
            for v in S:
                if deg[v] > d[v]:
                    w = 0.0
                    break
                w *= falling(d[v], deg[v])
            if w == 0.0:
                continue
            lr = log_R1(D_S, len(edges), two_m)
            if lr == -np.inf:
                continue
            tot += w * exp(lr)
    return tot


def E_X2_by_overlap(d, k):
    """E[X_k^2 | d] 按重叠 |S∩T| 分层: 返回 {nu: 该项的值}."""
    n = len(d)
    out = {}
    for S in itertools.combinations(range(n), k):
        for T in itertools.combinations(range(n), k):
            nu = len(set(S) & set(T))
            out[nu] = out.get(nu, 0.0) + P_both(d, S, T)
    return out
