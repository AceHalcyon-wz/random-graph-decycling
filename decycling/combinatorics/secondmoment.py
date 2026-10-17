# -*- coding: utf-8 -*-
"""诱导森林二阶矩的加权森林求值器（多变量 (z,y)-EGF，正确版）。

数学对象：完全加权图（r 个核节点，权重 s_1..s_r；u 个单点，权重 1；边 {a,b}
权重 lam*w_a*w_b）的森林生成函数
    W(s_1..s_r; u, lam) = sum_F lam^{|F|} prod_i w_i^{deg_i(F)}。
它与缩减恒等式一起给出诱导森林对的精确计数：
    B_j,k(lam) = sum_{g_J in Forest(J)} lam^{|g_J|} W(g_J; k-j, lam)^2
（g_S 与 g_T 在交叠 J 上必须一致，否则联合事件概率为零；收缩 g_J 的每个
分量得到一个核节点，其权重 = 分量大小 = 可附着点数）。

求值器：多类型 EGF。核节点 i 用各自变量 z_i（在指数中恰好出现一次），
单点用 EGF 变量 y。方程组（树上求和的不对称定理 / dissymmetry）：
    R_i = z_i exp(s_i Theta),  R_s = y exp(Theta),
    Theta = lam (sum_i s_i R_i + R_s),
    T_hat = sum_i R_i + R_s
            - [sum_{i<j} lam s_i s_j R_i R_j + lam s_i R_i R_s + (lam/2) R_s^2],
    ForestEGF = exp(T_hat),  W = u! [z_1..z_r y^u] ForestEGF。

实现：级数按 (mask, y-degree) 存储，mask 为 r 个核节点的使用位（无平方）。
formal exp 用导数递推 E_k = sum_{m=1}^k (m/k) S_m E_{k-m}（对 mask 卷积）。
第 10 轮初版把全部变量坍缩成单变量 t，对可区分顶点重复计数（test 0 即差
33.9 倍），本版为修正版；小轮廓经暴力枚举逐项钉死（tests 套件）。
"""
import math
from math import lgamma

from . import egf as egf_mod
from ..graphthy import mathcore


# ---------------------------------------------------------------------------
# (mask, k) 级数运算
# ---------------------------------------------------------------------------

def _mul(A, B, u_max):
    """级数乘法：y 方向 Cauchy，mask 方向无交并（有交跳过）。"""
    C = {}
    for (m1, k1), v1 in A.items():
        if v1 == 0.0:
            continue
        for (m2, k2), v2 in B.items():
            if m1 & m2:
                continue
            k = k1 + k2
            if k > u_max:
                continue
            key = (m1 | m2, k)
            C[key] = C.get(key, 0.0) + v1 * v2
    return C


def _scale(A, a):
    return {k: a * v for k, v in A.items()}


def _add(*series):
    C = {}
    for A in series:
        for k, v in A.items():
            C[k] = C.get(k, 0.0) + v
    return C


def _exp_series(S, u_max):
    """formal exp：E = exp(S) = sum_{t>=0} S^t / t!，S 无 (0,0) 常数项。

    mask 无平方（_mul 丢弃 mask 有交的项）且 S 每项满足 k+|mask| >= 1，
    故幂级数在有限步内自然截断。直接幂和（而非 y 分级导数递推）——
    后者在 S 含 (mask,0) 型非零项时丢失左因子（第 11 轮踩过的坑）。
    """
    E = {(0, 0): 1.0}
    Spow = {(0, 0): 1.0}
    for t in range(1, u_max + 65):
        Spow = _scale(_mul(Spow, S, u_max), 1.0 / t)
        if not Spow:
            break
        E = _add(E, Spow)
    return E


# ---------------------------------------------------------------------------
# 精确 W：多变量 EGF
# ---------------------------------------------------------------------------

def weighted_forest_count(sizes, u, lam):
    """W(s_1..s_r; u, lam)：收缩核节点 sizes + u 个单点的加权森林和（精确）。

    组合类（可区分原子；**禁止核-核边**——扩展森林若在两个 g_J 分量间
    连边，其 J-限制严格大于 g_J，会被按子森林重复计数，第 11 轮 test B 抓出）：
      R_i = z_i * exp(lam s_i R_s)
      R_s = y * prod_j (1 + lam s_j R_j) * exp(lam R_s)
    核节点是各自不同的原子；单点对其子节点中的核原子用 (1+) 乘积（每个
    至多一次），单点-单点用 exp（EGF 集合构造）。
    无根化用不对称定理：T_hat = sum R_i + R_s - (允许的边生根类)。
    形式拓扑下迭代 u+r+2 轮即得 y^u 以内精确系数。
    """
    r = len(sizes)
    full = (1 << r) - 1
    R = [{(1 << i, 0): 1.0} for i in range(r)]   # R_i = z_i
    Rs = {(0, 1): 1.0}                            # R_s = y
    for _ in range(u + r + 2):
        newR = []
        for i in range(r):
            E = _exp_series(_scale(Rs, lam * sizes[i]), u)
            Ri = {}
            for (mk, kk), v in E.items():
                if mk & (1 << i):
                    continue
                Ri[(mk | (1 << i), kk)] = v
            newR.append(Ri)
        P = {(0, 0): 1.0}
        for j in range(r):
            fj = _add({(0, 0): 1.0}, _scale(R[j], lam * sizes[j]))
            P = _mul(P, fj, u)
        E = _exp_series(_scale(Rs, lam), u)
        A = _mul(P, E, u)
        Rs = {(mk, kk + 1): v for (mk, kk), v in A.items() if kk + 1 <= u}
        R = newR
    # T_hat = sum R_i + R_s - [core-single + single-single edges]（无核-核项）
    That = _add(*R, Rs)
    for i in range(r):
        That = _add(That, _scale(_mul(R[i], Rs, u), -lam * sizes[i]))
    That = _add(That, _scale(_mul(Rs, Rs, u), -lam / 2))
    That = {k: v for k, v in That.items() if k != (0, 0)}
    F = _exp_series(That, u)
    return math.factorial(u) * F.get((full, u), 0.0)


def W_extension(sizes, u, lam):
    """W(g_J; u, lam)：核心分量 sizes = (s_1..s_r) + u 个新鲜单点。"""
    return weighted_forest_count(list(sizes), u, lam)


def enum_forests(k):
    """枚举 k 顶点全部森林（返回边集列表），k <= 8（验证用）。"""
    edges = [(i, j) for i in range(k) for j in range(i + 1, k)]
    out = []
    for mask in range(1 << len(edges)):
        par = list(range(k))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        fs = []
        ok = True
        for idx, (a, b) in enumerate(edges):
            if mask >> idx & 1:
                if find(a) == find(b):
                    ok = False
                    break
                par[find(a)] = find(b)
                fs.append((a, b))
        if ok:
            out.append(fs)
    return out


def brute_weighted_forest(w, lam, forbid_first=None):
    """枚举 K_m 全部边子集，直接算 sum_F lam^{|F|} prod w_i^{deg_i}（m <= 7）。

    forbid_first = r 时，前 r 个顶点之间的边被禁止（核-核边，与 W 的定义一致）。
    """
    m = len(w)
    edges = [(i, j) for i in range(m) for j in range(i + 1, m)]
    if forbid_first is not None:
        edges = [(a, b) for (a, b) in edges if not (a < forbid_first
                                                   and b < forbid_first)]
    total = 0.0
    for mask in range(1 << len(edges)):
        par = list(range(m))
        deg = [0] * m

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        e = 0
        ok = True
        for idx, (a, b) in enumerate(edges):
            if mask >> idx & 1:
                if find(a) == find(b):
                    ok = False
                    break
                par[find(a)] = find(b)
                deg[a] += 1
                deg[b] += 1
                e += 1
        if ok:
            total += lam ** e * math.prod(w[i] ** deg[i] for i in range(m))
    return total


def brute_pair_count(j, k, lam):
    """暴力 B_j,k(lam)：枚举森林对 (F_S, F_T)（|S|=|T|=k, |S 交 T|=j，J 上限制一致）。"""
    J = set(range(j))
    S = list(range(k))
    T = list(range(j)) + list(range(k, 2 * k - j))
    FS = enum_forests(k)
    total = 0.0
    for fs in FS:
        set_s = set(fs)
        rest_s = frozenset(e for e in fs if e[0] in J and e[1] in J)
        for ft in FS:
            rest_t = frozenset((T[a], T[b]) for (a, b) in ft
                               if T[a] in J and T[b] in J)
            if rest_s != rest_t:
                continue
            edges_u = set()
            edges_u |= set_s
            edges_u |= {(T[a], T[b]) for (a, b) in ft}
            total += lam ** len(edges_u)
    return total


def B_jk_exact(j, k, lam):
    """B_j,k(lam) = sum_{g_J} lam^{|g_J|} W(g_J; k-j, lam)^2（枚举 g_J，j <= 8）。"""
    u = k - j
    total = 0.0
    for gJ in enum_forests(j):
        par = list(range(j))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        for (a, b) in gJ:
            par[find(a)] = find(b)
        comp = {}
        for vtx in range(j):
            r0 = find(vtx)
            comp[r0] = comp.get(r0, 0) + 1
        W = W_extension(list(comp.values()), u, lam)
        total += lam ** len(gJ) * W * W
    return total


def F_uniform(m, lam):
    """均匀参照：F_m(lam) = lam^m m! [u^m] exp(T(u)/lam)（egf.py 精确表）。"""
    lnA = egf_mod.logA_table(m, lam)
    return math.exp(m * math.log(lam) + lgamma(m + 1) + lnA[m])


# ---------------------------------------------------------------------------
# 退火-退火（annealed-annealed）二阶矩率 R0（第 11 轮主线）
# ---------------------------------------------------------------------------
# E[X_a^2]/E[X_a]^2 按交叠 nu = j/n 分解；在 E[W^2] = E[W]^2 处取值（由
# Jensen，真率 R(nu) >= R0(nu)，故 max R0 > 0 即严格证伪朴素二阶矩）。
#
# R0(nu; a, c) = [H_m(nu) - 2 H(a)] - [nu ln(c nu) + 1/(2c)]
#                - c [(a-nu)^2 - nu^2/2]
# H_m = (nu, a-nu, a-nu, 1-2a+nu) 的多项熵（自然对数）；
# 中间项为定理 B 的 F_k(lam) 指数率 fk(nu)。端点自洽：R0(a) = -g(a)。

def Hm_multinomial(nu, a):
    """多项熵 H(nu, a-nu, a-nu, 1-2a+nu)（自然对数）。"""
    h = 0.0
    for q in (nu, a - nu, a - nu, 1 - 2 * a + nu):
        if q > 1e-300:
            h -= q * math.log(q)
    return h


def fk_rate(nu, c):
    """lim (1/n) ln F_{nu n}(lam)，lam = p/(1-p) ~ c/n（定理 B 已验证）。"""
    if nu <= 0:
        return 0.0
    return nu * math.log(c * nu) + 1 / (2 * c)


def R0_rate(nu, a, c):
    """退火-退火求和项的指数率（真率的下界）。"""
    return (Hm_multinomial(nu, a) - 2 * mathcore.H_binary(a)) - fk_rate(nu, c) \
        - c * ((a - nu) ** 2 - nu * nu / 2)


def annealed_summand_ln(n, k, j, c):
    """有限 n 精确退火求和项（对数和）：multinomial * (1-p)^DK / F_j。

    与 R0_rate 的渐近形式一致（n -> inf 时差 O(ln n / n)，经
    research/secondmoment/annealed_r0_verify.py 在 n=100..800 验证）。
    """
    from math import log1p
    p = c / n
    lam = p / (1 - p)
    ln_mult = (lgamma(n + 1) - lgamma(j + 1) - 2 * lgamma(k - j + 1)
               - lgamma(n - 2 * k + j + 1)
               - 2 * (lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)))
    dK = (2 * k - j) * (2 * k - j - 1) // 2 - 2 * (k * (k - 1) // 2)
    lnA = egf_mod.logA_table(j, lam)
    lnF_j = j * math.log(lam) + lgamma(j + 1) + lnA[j]
    return ln_mult + dK * log1p(-p) - lnF_j


def max_R0(a, c, n_nu=4000):
    """max_nu R0(nu; a, c) 与 argmax（nu 网格取 [max(0,2a-1), a]）。"""
    import numpy as np
    lo = max(0.0, 2 * a - 1.0)
    nus = np.linspace(lo + 1e-10, a - 1e-12, n_nu)
    vals = np.array([R0_rate(nu, a, c) for nu in nus])
    i = int(np.argmax(vals))
    return float(vals[i]), float(nus[i])


def alpha_2m0(c, n_nu=4000):
    """朴素二阶矩失效边界：max_nu R0 的零点（由负转正，二分 60 轮）。"""
    lo, hi = 0.3, 0.999
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        v, _ = max_R0(mid, c, n_nu)
        if v > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)
