# -*- coding: utf-8 -*-
"""精确对数域 DP: 森林按分量数的计数, 及其在两个模型下的一阶矩指数率.

本模块是 `decycling.condmoment` 闭式 (定理 F) 的**独立验证路径**: 不复用闭式,
完全从组合定义出发. 用于"校准点 + 独立验证"协议.

## 数学

    f_{k,j} = k! * [u^k] T(u)^t / t!,    t = k - j = 分量数,  T(u) = sum_{s>=1} s^{s-2} u^s / s!

(指数公式: 森林 = 无标号分量的集合, 每个分量为标号树, s 点树有 s^{s-2} 棵.)

递推 A_t = A_{t-1} * T / t, 即
    ln A_t[s] = logsumexp_{s'=1..s} ( ln A_{t-1}[s-s'] + ln tau_{s'} ) - ln t.

## 数值要点 (两轮实测踩坑, 留档)

  (i)  直接线性卷积 + rescale 不行: ln A_t[s] 沿 s 跨度达 660+ nat (k=680),
       两向量相乘在乘积处下溢为 0, 再取 log 得 -inf 并逐层扩散至整层 NaN.
  (ii) 线性规范 (gauge, 利用 (s-s')+s'=s 的等变性) 也不行: 核 ln tau_s ~ s 斜率
       恒为 +1, 与 L 的剖面形状完全不同, 单一斜率无法同时拉平两者; 实测活跃
       窗口从 82 个分量塌缩到 4 个.
  (iii) FFT 卷积更不行: 非负向量的直接卷积无抵消, 而 FFT 的动态范围仅 ~1e16,
       会把可忽略项抬到噪声地板并在后续层放大 (实测 n=800 溢出到 1e5 量级).
  (iv) 最终方案: 完全在 log 空间做逐行 log-sum-exp (max-plus 卷积 + 修正项),
       按行减行最大值. Toeplitz 视图用 stride_tricks 零拷贝构造 (含负步长),
       s' > s 的位置自动落在 -inf 前缀上被屏蔽.

## 自检

`forest_totals(k)` 应给出标号森林总数 1, 2, 7, 38, 291, 2932, 36961, 561948,
10026505, 205608540, ... (k = 1, 2, ...; OEIS A001858 自 a(1) 起).
与 Fraction 精确有理数递推逐位一致至 1e-15 (k <= 10 全序列校验).
"""
import numpy as np
from math import lgamma, log
from numpy.lib.stride_tricks import as_strided

__all__ = ["log_tau", "log_A_coeffs", "forest_totals",
           "exponent_gp", "exponent_gm", "FOREST_TOTALS_KNOWN"]


def log_tau(kmax):
    """lt[s] = ln tau_s = ln(s^{s-2}/s!), s = 0..kmax (lt[0] = -inf)."""
    out = np.full(kmax + 1, -np.inf)
    s = np.arange(1, kmax + 1, dtype=float)
    out[1:] = (s - 2) * np.log(s) - np.array([lgamma(x + 1) for x in s])
    return out


def log_A_coeffs(k, lt):
    """a[t] = ln( [u^k] T(u)^t / t! ),  t = 1..k.  见模块 docstring (iv)."""
    Lpad = np.full(2 * k + 1, -np.inf)        # 前缀 k 个 -inf 兼作 s' > s 的屏蔽
    st = Lpad.strides[0]
    L = lt.copy()                             # t = 1: A_1 = T(u)/1!
    out = np.full(k + 1, -np.inf)
    out[1] = L[k]
    for t in range(2, k + 1):
        Lpad[k:] = L                          # 每层必须由当前 L 重建视图
        toe = as_strided(Lpad[k:], shape=(k + 1, k + 1), strides=(st, -st))
        # toe[s,s'] = Lpad[k+s-s'] = L[s-s'] (s'<=s); s'>s 时索引 <k 落在 -inf 前缀
        V = toe + lt[None, :] - log(t)
        mx = V.max(axis=1)
        with np.errstate(invalid="ignore"):
            L = np.where(np.isfinite(mx),
                         mx + np.log(np.exp(V - mx[:, None]).sum(axis=1)), -np.inf)
        L[0] = -np.inf
        out[t] = L[k]
    return out


FOREST_TOTALS_KNOWN = (1, 2, 7, 38, 291, 2932, 36961, 561948, 10026505, 205608540)


def forest_totals(kmax=10):
    """标号森林总数 sum_t k! exp(a_t[k]), k = 1..kmax (自检序列)."""
    lt = log_tau(kmax)
    seq = []
    for k in range(1, kmax + 1):
        a = log_A_coeffs(k, lt[:k + 1])
        m = a[1:].max()
        seq.append(float(np.exp(a[1:] - m).sum() * np.exp(m) * np.exp(lgamma(k + 1))))
    return seq


def _log_binom(nn, kk):
    if kk < 0 or kk > nn:
        return -np.inf
    return lgamma(nn + 1) - lgamma(kk + 1) - lgamma(nn - kk + 1)


def exponent_gp(n, c, alpha):
    """精确 (1/n) ln E_{G(n,c/n)}[X_alpha]  (独立路径, 不复用闭式)."""
    k = int(round(alpha * n))
    p = c / n
    K2 = k * (k - 1) // 2
    a = log_A_coeffs(k, log_tau(k))
    lam = p / (1 - p)
    terms = np.array([a[t] + (k - t) * log(lam) + (K2 - (k - t)) * log(1 - p)
                      for t in range(1, k + 1) if np.isfinite(a[t])])
    mx = terms.max()
    return (_log_binom(n, k) + lgamma(k + 1) + mx
            + log(np.exp(terms - mx).sum())) / n


def exponent_gm(n, c, alpha):
    """精确 (1/n) ln E_{G(n,m=cn/2)}[X_alpha]  (独立路径, 不复用闭式)."""
    k = int(round(alpha * n))
    m = int(round(c * n / 2))
    N = n * (n - 1) // 2
    K2 = k * (k - 1) // 2
    a = log_A_coeffs(k, log_tau(k))
    terms = np.array([a[t] + _log_binom(N - K2, m - (k - t)) - _log_binom(N, m)
                      for t in range(1, k + 1) if np.isfinite(a[t])])
    mx = terms.max()
    return (_log_binom(n, k) + lgamma(k + 1) + mx
            + log(np.exp(terms - mx).sum())) / n
