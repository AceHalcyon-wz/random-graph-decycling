# -*- coding: utf-8 -*-
"""
定理 B 的森林计数指数生成函数工具 (对数域精确递推).

数学恒等式 (全部精确, 无近似):
  E[# induced forests of size k] = binom(n,k) (1-p)^K Sum_j N_j(k) x^{k-j},
    p = c/n, x = p/(1-p), K = binom(k,2), N_j(k) = k 个标号顶点上 j 分量无根森林数.
  Sum_j N_j(k) x^{k-j} = x^k * k! * [u^k] exp(T(u)/x),
    T(u) = y - y^2/2,  y = u e^y   (无根树 EGF, tau_m = m^{m-2}/m!).
  [u^k] exp(g(u)) 递推:  k a_k = Sum_{m=1}^k m g_m a_{k-m}.   <- 对数域精确实现

候选指数 (V2/V3 对比用):
  s_user    定理 B 的指数: H - c a^2/2 + a ln(c a) + 1/(2c)
  s_tree    裸树版本 (偏小, 漏 +1/(2c))
  s_forest  有根森林候选 (偏大, 误用有根计数)
  s_raw     仅熵-边项
"""
import math

import numpy as np
from math import lgamma, log1p

from ..graphthy.mathcore import H_binary


def ln_tau(m):
    """ln tau_m, tau_m = m^{m-2}/m! (无根树 EGF 系数; tau_1 = 1)."""
    if m == 1:
        return 0.0
    return (m - 2) * math.log(m) - lgamma(m + 1)


def ln_tau_rooted(m):
    """ln t_m, t_m = m^{m-1}/m! (Cayley 有根树 EGF 系数; t_1 = 1)."""
    if m == 1:
        return 0.0
    return (m - 1) * math.log(m) - lgamma(m + 1)


def _lse(v):
    """log-sum-exp (v 为对数域数组; 全 -inf 时返回 -inf)."""
    v = np.asarray(v, dtype=float)
    if v.size == 0:
        return -np.inf
    M = float(v.max())
    if not np.isfinite(M):
        return -np.inf if M < 0 else M
    return M + math.log(float(np.exp(v - M).sum()))


def unicyclic_ln_coeffs(kmax):
    """ln c_m, c_m = [v^m] C(v), C(v) = 连通单环(单圈)图的 EGF.

    标准恒等式 (Wright / JKL P 的 "excess" 理论):
        C(v) = sum_{k>=3} T(v)^k / (2k) = -1/2 ln(1-T) - T/2 - T^2/4,
        T(v) = sum_{m>=1} m^{m-1} v^m / m!  (有根树 EGF, T(1/e) = 1).
    第一个形式显示系数全非负 (c_1 = c_2 = 0), 第二个形式给出奇点结构:
    v -> 1/e 时 1-T ~ sqrt(2(1-ev)), 故 C(v) ~ -(1/4)ln(2(1-ev)) 只是**对数**发散,
    exp(C) ~ (2(1-ev))^{-1/4} 只是**代数**发散 —— 这是定理 E 的关键: 允许单环
    分量只带来 k^{1/4} 的多项式因子, 不改变指数率.

    实现走对数域 (ln t_m ~ m, 直接相乘在 m~1e3 即溢出):
        C'(v) = (1/2) T'(v) T(v)^2 / (1-T(v)),  H := T^2/(1-T) 满足
        (1-T) H = T^2  =>  h_n = [v^n]T^2 + sum_{j=1}^n t_j h_{n-j},
        m c_m = (1/2) sum_{a=0}^{m-1} (a+1) t_{a+1} h_{m-1-a}.
    复杂度 O(kmax^2) 次向量运算; 结果与 x 无关, 同一 kmax 可复用.
    """
    lt = np.full(kmax + 1, -np.inf)
    for m in range(1, kmax + 1):
        lt[m] = ln_tau_rooted(m)
    ltt = np.full(kmax + 1, -np.inf)          # ln [v^n] T^2
    for n in range(2, kmax + 1):
        a = np.arange(1, n)
        ltt[n] = _lse(lt[a] + lt[n - a])
    lh = np.full(kmax + 1, -np.inf)           # ln [v^n] T^2/(1-T)
    for n in range(2, kmax + 1):
        j = np.arange(1, n + 1)
        lh[n] = _lse(np.concatenate(([ltt[n]], lt[j] + lh[n - j])))
    lc = np.full(kmax + 1, -np.inf)
    for m in range(3, kmax + 1):              # c_1 = c_2 = 0
        a = np.arange(0, m)
        lc[m] = _lse(np.log(a + 1.0) + lt[a + 1] + lh[m - 1 - a]) - math.log(2.0 * m)
    return lc


def logA_table_pseudo(kmax, x, lc=None):
    """ln a_k, a_k = [v^k] exp(T_ur(v)/x + C(v)) —— 伪森林计数的对数域递推.

    与 logA_table (纯森林, exp(T_ur(v)/x)) 的**唯一**差别是指数上多出 C(v):
    树分量按 x^{|V|-1} 加权 -> T_ur(v)/x; 单环分量按 x^{|V|} 加权 -> C(v) (不除 x).
    """
    if lc is None:
        lc = unicyclic_ln_coeffs(kmax)
    lnx = math.log(x)
    lg = np.full(kmax + 1, -np.inf)           # ln g_m, g_m = tau_m/x + c_m
    for m in range(1, kmax + 1):
        lg[m] = _lse(np.array([ln_tau(m) - lnx, lc[m]]))
    ln_w = np.full(kmax + 1, -np.inf)
    ms = np.arange(kmax + 1)
    for m in range(1, kmax + 1):
        ln_w[m] = math.log(m) + lg[m]
    lnA = np.empty(kmax + 1)
    lnA[0] = 0.0
    ln_k = np.log(np.maximum(ms, 1))
    for k in range(1, kmax + 1):
        v = ln_w[1:k + 1] + lnA[k - 1::-1]
        M = v.max()
        lnA[k] = M + math.log(float(np.exp(v - M).sum())) - ln_k[k]
    return lnA


def logA_table(kmax, x):
    """ln a_k, a_k = [u^k] exp(T(u)/x), 对数域递推 (float, 相对误差 ~1e-13)."""
    lnx = math.log(x)
    ln_w = np.empty(kmax + 1)          # ln_w[m] = ln(m * g_m) = ln m + ln tau_m - ln x
    ms = np.arange(0, kmax + 1)
    ln_w[0] = -np.inf
    for m in range(1, kmax + 1):
        ln_w[m] = math.log(m) + ln_tau(m) - lnx
    lnA = np.empty(kmax + 1)
    lnA[0] = 0.0
    ln_k = np.log(np.maximum(ms, 1))
    for k in range(1, kmax + 1):
        v = ln_w[1:k + 1] + lnA[k - 1::-1]
        M = v.max()
        s = M + math.log(float(np.exp(v - M).sum()))
        lnA[k] = s - ln_k[k]
    return lnA


def lnE_forests(n, k, c, lnA):
    """ln E[# induced forests of size k] on G(n, c/n), 给定 lnA 表 (x = c/(n-c))."""
    p = c / n
    x = c / (n - c)
    K = k * (k - 1) // 2
    return (lgamma(n + 1) - lgamma(n - k + 1)
            + K * log1p(-p) + k * math.log(x) + lnA[k])


def lnE_pseudoforests(n, k, c, lnA):
    """ln E[# induced pseudoforests of size k] on G(n, c/n) (给定伪森林 lnA 表).

    与 lnE_forests 形式相同, 只是把森林计数换成伪森林计数
    (每项分量允许恰有一个环). 由森林是伪森林的特例, 必有
    lnE_pseudoforests >= lnE_forests; 定理 E 断言两者之差为 O(ln k).
    """
    p = c / n
    x = c / (n - c)
    K = k * (k - 1) // 2
    return (lgamma(n + 1) - lgamma(n - k + 1)
            + K * log1p(-p) + k * math.log(x) + lnA[k])


def brute_force_pseudoforest_counts(k):
    """枚举 K_k 全部边子集, 返回 cnt[e] = 恰好 e 条边的伪森林数.

    伪森林 = 每个连通分量是树或单环分量, 即每个分量满足 e_i <= v_i
    (逐分量判定, 不能用总量 e <= v 替代: 一个双环分量与一棵树可以相加抵消).
    """
    edges = [(i, j) for i in range(k) for j in range(i + 1, k)]
    cnt = [0] * (k + 1)
    for mask in range(1 << len(edges)):
        par = list(range(k))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        e = 0
        mm = mask
        idx = 0
        while mm:
            if mm & 1:
                ra, rb = find(edges[idx][0]), find(edges[idx][1])
                if ra != rb:
                    par[ra] = rb
                e += 1
            mm >>= 1
            idx += 1
        vcomp = {}
        ecomp = {}
        mm = mask
        idx = 0
        while mm:                      # 第二遍: 只统计分量内边数
            if mm & 1:
                r = find(edges[idx][0])
                ecomp[r] = ecomp.get(r, 0) + 1
            mm >>= 1
            idx += 1
        for i in range(k):
            r = find(i)
            vcomp[r] = vcomp.get(r, 0) + 1
        if all(ecomp.get(r, 0) <= v for r, v in vcomp.items()):
            cnt[e] += 1
    return cnt


def brute_force_forest_counts(k):
    """枚举 K_k 全部边子集, 返回 cnt[e] = 恰好 e 条边的森林数 (e = k - j)."""
    edges = [(i, j) for i in range(k) for j in range(i + 1, k)]
    cnt = [0] * (k + 1)
    for mask in range(1 << len(edges)):
        # 并查集判森林: e 条边, 无环 <=> 连通分量数 = k - e
        par = list(range(k))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        e = 0
        acyclic = True
        mm = mask
        idx = 0
        while mm:
            if mm & 1:
                ra, rb = find(edges[idx][0]), find(edges[idx][1])
                if ra == rb:
                    acyclic = False
                    break
                par[ra] = rb
                e += 1
            mm >>= 1
            idx += 1
        if acyclic:
            cnt[e] += 1
    return cnt


# ----------------------------------------------------------------------------
# 候选指数
# ----------------------------------------------------------------------------

def s_user(a, c):
    return H_binary(a) - c * a * a / 2 + a * math.log(c * a) + 1 / (2 * c)


def s_tree(a, c):
    return H_binary(a) - c * a * a / 2 + a * math.log(c * a)


def s_forest(a, c):
    return H_binary(a) - c * a * a / 2 + a * math.log(1 + c * a)


def s_raw(a, c):
    return H_binary(a) - c * a * a / 2
