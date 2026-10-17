# -*- coding: utf-8 -*-
"""定理 F —— 条件化一阶矩下界 (第 12 轮核心结果).

## 动机

退火一阶矩 E_p[X] 是混合: E_p[X] = sum_m P(m) E[X | m]. 由于 X (诱导森林数)
与总边数 m 强负相关, 该和被 **非典型** 的 m (偏移 Theta(n)) 主导. 条件化到典型
m = cn/2 (即 G(n,m) 模型) 可指数级压低计数, 从而把下界 1-alpha*(c) 抬升到
1-alpha_m(c). 这是"退火 -> 典型性条件化"的标准机制在本问题上的首次执行.

## 推导 (全部可独立复算)

记 f_{k,j} = # k 点 j 边的标号森林, F_k(lam) = sum_j f_{k,j} lam^j.

**(1) 森林生成函数的双参数率函数.** 用"巨树 + 临界尘埃"剖分变分 (尘埃剖面
nu_s = (1/l) s^{s-2} x^s/s!, 凝聚时 x = 1/e) 得闭式, 令 lam = l/n, k = a n:

    fk(a, l) := lim (1/n) ln F_{an}(l/n)
              = a ln(a l) + 1/(2 l)     若 a l >= 1   (凝聚, 尘埃承载 1/l)
              = a^2 l / 2               若 a l <  1   (非凝聚, 全尘埃)

  凝聚分支在 l = c 处还原为定理 B 的已知常数 a ln(ca) + 1/(2c) (自检通过).

**(2) Legendre 逆** (给出森林按边密度的计数率):

    phihat(b; a) := lim [ (1/n) ln f_{an, bn} - b ln n ]
                  = b - b ln(2b/a^2)                      若 b <= a/2
                  = a ln a - (a-b) ln(2(a-b)) + (a-b)     若 b >= a/2

**(3) 两个模型的指数率.**  N = C(n,2), K2 = C(k,2), m = (c/2)n, j = b n:

  G(n, c/n)   : g_p(a) = H(a) - c a^2/2 + fk(a, c)                     (= 定理 B 的 g)
  G(n, m=cn/2): g_m(a) = H(a) + max_{0<=b<=min(a,c/2)} [ phihat(b;a)
                          + (c/2 - b) ln((1-a^2)/(c-2b)) + (c/2) ln c - b ]

  因 E_p[X] >= P(m=m_0) E_{n,m_0}[X] 且 P(m_0) = e^{-o(n)}, 恒有 g_m <= g_p,
  故 alpha_m <= alpha*, 即新下界 1-alpha_m >= 1-alpha*.

## 严格性

m(G) 在 G(n,c/n) 中集中于 cn/2 (波动 O(sqrt n)), 故对固定 eps > 0,
A_eps = {|m - cn/2| <= eps n} 是 whp 事件. 于是
    P(存在 size >= an 的诱导森林) <= P(A_eps^c) + sup_{m in A_eps} E_{n,m}[X],
先令 n -> oo 再令 eps -> 0, 由 g_m 对 c 的连续性得: **g_m(a,c) < 0 蕴含 whp
φ(G)/n >= 1 - a**. 无需任何非严格输入.

## 数值确认

`research/bounds/firstmoment_cond_m_verify.py` 用完全独立的精确 DP 路径 (对数域 max-plus 卷积,
与 Fraction 精确有理数一致至 1e-15) 在 n = 200..1600 上验证 g_p 与 g_m 均为
自下方单调收敛, Richardson 外推与闭式相差 < 5e-4 (c = 3, 8 各一组).
"""
import numpy as np
from math import log

__all__ = ["Hbin", "fk", "phihat", "phihat_vec", "g_p", "g_m",
           "threshold", "alpha_star", "alpha_m", "lower_bound", "FK_NOTE"]


def Hbin(a):
    """自然对数二元熵 H(a) = -a ln a - (1-a) ln(1-a)."""
    if a <= 0 or a >= 1:
        return 0.0
    return -a * log(a) - (1 - a) * log(1 - a)


def fk(a, l):
    """(1/n) ln F_{an}(l/n): 森林生成函数指数率 (双分支闭式)."""
    if a * l >= 1:
        return a * log(a * l) + 1.0 / (2 * l)
    return a * a * l / 2.0


def phihat(b, a):
    """(1/n) ln f_{an,bn} - b ln n —— fk 对 ln(fugacity) 的 Legendre 逆.

    标量入口; 向量化版本见 `phihat_vec` (`g_m` 与阈值扫描使用).
    """
    if b <= 0:
        return 0.0
    if b <= a / 2:
        return b - b * log(2 * b / (a * a))
    return a * log(a) - (a - b) * log(2 * (a - b)) + (a - b)


def phihat_vec(bs, a):
    """phihat 的 numpy 向量化版本 (bs 为数组, a 为标量).

    两分支在 b = a/2 处相接; 数值上直接按分支取值即可, 分支点处两支相差
    < 1e-15 (已被 test_theoremF_legendre_duality 的 Legendre 对偶性覆盖).
    """
    bs = np.asarray(bs, dtype=float)
    out = np.empty_like(bs)
    lo = bs <= a / 2
    blo = np.maximum(bs[lo], 1e-300)
    out[lo] = blo - blo * np.log(2 * blo / (a * a))
    d = np.maximum(a - bs[~lo], 1e-300)
    out[~lo] = a * log(a) - d * np.log(2 * d) + d
    out[bs <= 0] = 0.0
    return out


def g_p(a, c):
    """G(n, c/n) 退火一阶矩指数率 (= 定理 B 的 g)."""
    return Hbin(a) - c * a * a / 2 + fk(a, c)


def g_m(a, c, ngrid=20001):
    """G(n, m=cn/2) 条件化一阶矩指数率 (定理 F).

    内部对边密度 b 取 max。phihat 已向量化, 网格默认加细到 20001 点
    (原 4001 点的标量循环是阈值扫描的性能瓶颈)。
    """
    bmax = min(a, c / 2) - 1e-12
    if bmax <= 0:
        return Hbin(a)
    bs = np.linspace(1e-9, bmax, ngrid)
    ph = phihat_vec(bs, a)
    # a -> 1 时 1-a^2 -> 0, 对数项的真数可同时趋于 0；用 clip 避免 -inf 告警
    # (对应项本身应贡献 -inf，clipping 到 1e-300 只影响数值不影响的率的上确界)
    arg = np.maximum((1 - a * a) / np.maximum(c - 2 * bs, 1e-300), 1e-300)
    val = ph + (c / 2 - bs) * np.log(arg) + (c / 2) * log(c) - bs
    return Hbin(a) + float(val.max())


def _root(f, c, n_coarse=400, hi=0.999999, tol=1e-11):
    """f 在 (1/c, 1) 内的首个零点 (f 递减).

    粗扫定位 + 二分精化。原实现为 6000 点等距线性扫描，精度仅 ~1.7e-4 且随
    ngrid 线性变慢；改为粗扫 400 点（~1e-3）后二分到 tol，精度提升 5 个量级
    且调用次数由 O(ngrid) 降为 O(log(1/tol))。
    """
    lo = 1.0 / c + 1e-9
    if f(lo) < 0:
        return float(lo)
    prev = lo
    for a in np.linspace(lo, hi, n_coarse)[1:]:
        if f(a) < 0:
            while a - prev > tol:
                mid = 0.5 * (prev + a)
                if f(mid) < 0:
                    a = mid
                else:
                    prev = mid
            return float(0.5 * (prev + a))
        prev = a
    return None


def threshold(rate_fn, c, n_coarse=400, hi=0.999999, tol=1e-11):
    """一阶矩指数率的求根器（公共 API）: rate_fn 在 (1/c, 1) 内的首个零点.

    alpha_star / alpha_m 的共同实现; 留档脚本亦可对自定义指数率取阈值,
    无需各自复制粗扫+二分的逻辑. rate_fn 须在 (1/c, 1) 上递减.
    """
    return _root(rate_fn, c, n_coarse=n_coarse, hi=hi, tol=tol)


def alpha_star(c):
    """退火 (G(n,p)) 一阶矩阈值 alpha*(c) —— 定理 B."""
    return _root(lambda a: g_p(a, c), c)


def alpha_m(c):
    """条件化 (G(n,m)) 一阶矩阈值 alpha_m(c) —— 定理 F."""
    return _root(lambda a: g_m(a, c), c)


def lower_bound(c, psi=None):
    """下界 l(c) = max{ Psi(c), 1 - alpha_m(c) }, 兼容旧版 1 - alpha*(c)."""
    from ..graphthy import mathcore as mc
    if psi is None:
        psi = mc.bounds(c).get("Psi")
    am = alpha_m(c)
    ap = alpha_star(c)
    return dict(c=c, psi=psi, alpha_star=ap, alpha_m=am,
                one_minus_alpha_star=1 - ap if ap else None,
                one_minus_alpha_m=1 - am if am else None,
                l_new=max(psi, 1 - am) if am else psi,
                l_old=max(psi, 1 - ap) if ap else psi)


FK_NOTE = (
    "fk(a,l) = a ln(al) + 1/(2l) (al>=1, 凝聚) 或 a^2 l/2 (al<1); "
    "凝聚分支 l=c 处还原 a ln(ca) + 1/(2c)"
)
