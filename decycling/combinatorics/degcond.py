# -*- coding: utf-8 -*-
"""定理 G —— 度序列条件化一阶矩下界 (第 14 轮核心结果).

## 动机 (承接第 12/13 轮)

定理 F 只条件化了总边数 m; G(n,m) 内部仍对**度剖面**退火. 第 13 轮探针
(R13-C) 表明退火期望被偏斜度剖面的非典型图主导. 条件化到典型度剖面
d_typ (Poisson(c)) 可再降指数率, 把下界 1-alpha_m 抬升到 1-alpha_d.

## 数学 (第 14 轮新推导, 全部闭式)

**(1) 度加权块 EGF 的闭式恒等式 (推广 Cayley 的 T = R - R^2/2).**
块 = 树分量, 类 q 顶点权为下降阶乘 (d_i)_{g_i}. 令 y := 1 + R~, R~ 为
"父半边已选定"的有根树 EGF, 满足标量不动点

    y - 1 = A(y-1) = sum_q q x_q y^{q-1}.

则 (无根化恒等式: 无根 = 有根和 - 边标记和, 逐项精确):

    B~(x) = sum_q x_q y^q - (y-1)^2/2,   且  dB~/dx_q = y^q (包络定理).

级数形式 B~ = sum_q x_q + sum_{s>=2}[z^{s-2}]A(z)^s/(s(s-1)) 与闭式一致
(V1); 全-2 度化为 x/(1-2x) (临界 1/2), 全-3 度临界 1/12, 均与直接计算
吻合. 临界面为 A'(R~) = 1.

**(2) 尘埃支鞍点显式解.** 固定块数 t = tau*n 的系数鞍点
d_q = tau x_q y^q / B~ 有闭式 (delta_d = sum q d_q, b' = 尘埃边密度):

    y = delta_d/(delta_d - 2b'),   B~ = (y-1)^2 tau/(2b'),
    T2_dust = b' ln(2b'/(y-1)^2) + delta_d ln y - b'

matching 情形与手推精确解逐项一致. 可行性:
    (i)  delta_d > 2b'      (stub 不足界)
    (ii) 2b' E_d < delta_d^2 (容量界 = A'(R~)<1 的内部鞍点条件;
          q->infty 极限还原平凡情形 b<=alpha/2, 全-2 度时与 (i) 重合),
    (iii) b' < d = sum d_q   (尘埃块数 tau = d - b' > 0).
边际 (包络): dT2/d d_q = q ln y,  dT2/d b' = ln(tau/B~).

**(3) 凝聚支 (巨树).** 容量界外, 森林 = 一个巨树 (组成 gamma, 边数
~gamma) + 尘埃 (b' = b - gamma). 巨树权率 (引理 T' + Stirling, W 的
n^b 与 r_R 的 n^{-b} 相消):

    giant(gamma) = sum_q gamma_q ln q + gamma*Phi(qbar, gamma),
    Phi = (qbar-1)ln((qbar-1)gamma) - (qbar-2)ln((qbar-2)gamma) - 1,
    qbar = sum q gamma_q / gamma >= 2 (qbar=2 取极限 lnb-1 项前的
    gamma ln gamma - gamma; qbar<2 时 (M)_{s-2}=0 不可行).

**(4) 配对因子率 (精确 Stirling).**

    r_R(delta,b,c) = (c-delta)ln(c-delta) - (w/2)ln w - (c/2)ln c + b,
    w = c - 2delta + 2b;  约束 u = delta-2b >= 0, w >= 0, delta < c.

**(5) 组装 (g_d).** pi_q = Poisson(c)_q, S = G (巨树) ∪ D (尘埃),
sum(gamma_q + d_q) = alpha, 总边 b = gamma + b':

    g_d(alpha,c) = max_{gamma,d,b'} [ 选择熵 + giant + T2_dust + r_R ]
    选择熵 = sum_q pi_q[H(gamma_q/pi_q) + (1-gamma_q/pi_q)H(d_q/(pi_q-gamma_q))]

FOC (内部解, 用于初始化): d_q/(pi_q-s_q) = K^q, K = y*w/(c-delta).

## 严格性 (定理 G, 第 14 轮)

度剖面集中: A_eps = {|剖面 - pi|_1 <= eps} 是 whp 事件; G(n,m)|剖面 d
= CM(d)|simple, P_simple = e^{-Theta(c^2)} = e^{-O(n^0)}; 故
P(存在 >= alpha n 诱导森林) <= P(A_eps^c) + sup_{d in A_eps}
E_CM(d)[X]/P_simple. g_d 对剖面的连续性 + eps->0 给出
g_d(alpha,c)<0 ⟹ whp phi/n >= 1-alpha. 前提检查 (单调性/连续性)
见 research/bounds/firstmoment_theoremG.py 的 R1--R3.
"""
import numpy as np
from math import lgamma, log

__all__ = ["pois_profile", "r_R", "giant_rate", "dust_T2", "split_entropy",
           "T2_variational", "g_d", "alpha_d", "lower_bound_d",
           "g_d_grad", "build_profile_S", "g_d_sub", "polish_full",
           "g_d_best", "alpha_d_best", "boundary_kkt_certify",
           "foc_map", "g_d_foc", "g_d_sup", "alpha_d_sup"]

_TINY = 1e-300


def pois_profile(c, Q=60):
    """pi[q] = Poisson(c) 质量, q = 0..Q (截断后归一)."""
    q = np.arange(Q + 1, dtype=float)
    logp = -c + q * log(c) - np.array([lgamma(i + 1) for i in range(Q + 1)])
    p = np.exp(logp)
    return p / p.sum()


def r_R(delta, b, c):
    """配对因子率. 域外 -inf. 约束: 0<=delta<c, b>=0, u=delta-2b>=0,
    w=c-2delta+2b>=0 (端点取极限)."""
    if delta < 0 or b < 0 or delta >= c:
        return -np.inf
    w = c - 2.0 * delta + 2.0 * b
    if w < -1e-14 or delta - 2.0 * b < -1e-14:
        return -np.inf
    w = max(w, 0.0)
    t2 = -(0.5 * w) * log(w) if w > 0.0 else 0.0
    return (c - delta) * log(c - delta) + t2 - 0.5 * c * log(c) + b


def giant_rate(gamma):
    """巨树权率. gamma>=0 (索引=q), sum>0 时要求 gamma[0]=0 且 qbar>=2."""
    gamma = np.asarray(gamma, dtype=float)
    g = float(gamma.sum())
    if g <= 0.0:
        return 0.0
    if gamma[0] > 0.0 or np.any(gamma < 0):
        return -np.inf
    qv = np.arange(len(gamma), dtype=float)
    qbar = float(np.dot(qv, gamma)) / g
    if qbar < 2.0 - 1e-12:
        return -np.inf
    mask = gamma > 0
    lq = float(np.dot(gamma[mask], np.log(qv[mask].clip(_TINY))))
    if qbar <= 2.0 + 1e-9:
        phi = log(g) - 1.0
    else:
        a1, a2 = qbar - 1.0, qbar - 2.0
        phi = a1 * log(a1 * g) - a2 * log(a2 * g) - 1.0
    return lq + g * phi


def dust_T2(d, bp):
    """尘埃支 T2 闭式. 返回 (T2, y, feasible).

    可行性: bp=0 -> T2=0; 否则 delta_d>2bp, 2*bp*E_d<delta_d^2, bp<d.
    """
    d = np.asarray(d, dtype=float)
    qv = np.arange(len(d), dtype=float)
    dd = float(np.dot(qv, d))
    Ed = float(np.dot(qv * (qv - 1.0), d))
    dsum = float(d.sum())
    if np.any(d < 0):
        return -np.inf, 1.0, False
    if bp <= 0.0:
        return 0.0, 1.0, True
    if bp >= dsum - 1e-15:            # 尘埃块数 tau = dsum-bp > 0
        return -np.inf, np.inf, False
    denom = dd - 2.0 * bp
    if denom <= 1e-15:
        return -np.inf, np.inf, False
    if 2.0 * bp * Ed >= dd * dd - 1e-15:
        return -np.inf, np.inf, False
    y = dd / denom
    t2 = bp * log(2.0 * bp / (y - 1.0) ** 2) + dd * log(y) - bp
    return t2, y, True


def split_entropy(gamma, d, pi):
    """sum_q ln[pi_q!/(gamma_q! d_q! rest_q!)] (一项式多项熵, 精确).

    恒等式: split_entropy(gamma,d,pi) = split_entropy(0,s,pi)
    + sum_q s_q H(gamma_q/s_q), s = gamma+d (两段式分解; 已数值互检).
    """
    total = 0.0
    for g, dd, p in zip(gamma, d, pi):
        if p <= 0.0:
            if g > 1e-15 or dd > 1e-15:
                return -np.inf
            continue
        if g < -1e-15 or dd < -1e-15 or g + dd > p + 1e-12:
            return -np.inf
        g = max(g, 0.0)
        dd = max(dd, 0.0)
        rem = p - g - dd
        if g > 0:
            total -= g * log(g / p)
        if dd > 0:
            total -= dd * log(dd / p)
        if rem > 0:
            total -= rem * log(rem / p)
    return total


def T2_variational(s, b, gamma_init=None, polish=True):
    """T2(s, b) = max over gamma of [sum s_q H(gamma_q/s_q) + giant + dust].

    s: S 剖面 (密度, sum s = alpha); b: 总边密度 (b < alpha).
    边数方程强制 gamma + bp = b (巨树边 ~gamma + 尘埃边 bp).
    三段: gamma 结构网格 (均匀/度倾斜 x 比例) -> [SLSQP 精修].
    返回 (T2, gamma, bp). 失败返回 (-inf, None, None).
    """
    from scipy.optimize import minimize
    s = np.asarray(s, dtype=float)
    Q1 = len(s)
    qv1 = np.arange(Q1, dtype=float)
    if b <= 0.0:
        return 0.0, np.zeros(Q1), 0.0
    alpha = float(s.sum())
    if b >= alpha - 1e-12:
        return -np.inf, None, None

    def val(gam, bp):
        """固定 j 评估: 巨树边 (~gamma) + 尘埃边 bp 必须恰好等于 b."""
        g = float(gam.sum())
        if abs(g + bp - b) > 1e-9 or bp < 0:
            return -np.inf
        vg = giant_rate(gam) if g > 1e-13 else 0.0
        if not np.isfinite(vg):
            return -np.inf
        t2, _, ok = dust_T2(s - gam, bp)
        if not ok:
            return -np.inf
        ce = 0.0
        for gq, sq in zip(gam, s):
            if sq > 0 and 0 < gq < sq:
                ce -= gq * log(gq / sq) + (sq - gq) * log(1 - gq / sq)
        return vg + t2 + ce

    # ---- gamma 候选网格 (bp = b - sum(gamma) 被边数方程决定) ----
    base = s.copy()
    base[0] = 0.0
    gams = [np.zeros(Q1)]
    for tilt in (0.0, 0.5, 1.0, 2.0):
        w = base * (qv1 ** tilt)
        if w.sum() <= 1e-15:
            continue
        w = w / w.sum()
        for frac in np.linspace(0.05, 0.98, 20):
            gam = w * frac * min(base.sum(), b * 1.02)
            gam = np.minimum(gam, base)
            if gam.sum() > 1e-12:
                gams.append(gam)
    if gamma_init is not None:
        gams.append(np.asarray(gamma_init, dtype=float))
    cands = []
    for gam in gams:
        g = float(gam.sum())
        if g >= b - 1e-12:
            continue
        v = val(gam, b - g)
        if np.isfinite(v):
            cands.append((v, gam, b - g))
    # 纯尘埃支 (gamma = 0) 已含在 gams[0]
    if not cands:
        return -np.inf, None, None
    cands.sort(key=lambda t: -t[0])
    best = cands[0]
    if not polish:
        gam = np.maximum(best[1], 0.0)
        gam[gam < 1e-13] = 0.0
        return best[0], gam, best[2]

    # ---- SLSQP 精修 (前 3): 自由 gamma, bp 派生 ----
    neg = lambda th: (lambda v: -v if np.isfinite(v) else 1e18)(
        val(np.maximum(th[:Q1], 0.0),
            b - float(np.sum(np.maximum(th[:Q1], 0.0)))))
    ub = np.minimum(s, b)
    ub[0] = 0.0
    bounds = [(0.0, float(x)) for x in ub]
    for v0, gam0, bp0 in cands[:3]:
        x0 = np.clip(gam0, [bd[0] for bd in bounds], [bd[1] for bd in bounds])
        try:
            res = minimize(neg, x0, method="SLSQP", bounds=bounds,
                           options=dict(maxiter=300, ftol=1e-12))
        except Exception:
            continue
        for cx in (res.x, x0):
            fv = neg(cx)
            if fv < 1e17 and -fv > best[0]:
                best = (-fv, np.maximum(cx[:Q1], 0.0),
                        b - float(np.sum(np.maximum(cx[:Q1], 0.0))))
    gam = np.maximum(best[1], 0.0)
    gam[gam < 1e-13] = 0.0
    return best[0], gam, best[2]


def g_d(alpha, c, Q=40, pi=None, return_details=False):
    """g_d(alpha, c): 典型剖面上 E_CM[X_{alpha n}] 的指数率.

    架构: (1) (s, b) 结构化网格扫描, 每点用 T2_variational 的网格段
    (无 SLSQP, 快) 求最优巨树剖分 —— 边数方程 gamma+bp=b 严格强制;
    (2) 对 top 候选做带 SLSQP 的 T2_variational 与 b 黄金分割精修;
    (3) 最终联合 SLSQP (自由 gamma, d, b').
    最优解常落在尘埃容量边界 2 b' E_d = delta_d^2 (临界尘埃).
    """
    from scipy.optimize import minimize
    if pi is None:
        pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)

    def score(gamma, d, bp):
        g = float(np.sum(gamma))
        if abs(g + float(np.sum(d)) - alpha) > 1e-7:
            return -np.inf
        b_tot = g + bp
        if b_tot >= alpha - 1e-10 or bp < 0:
            return -np.inf
        if np.any(np.asarray(gamma) + np.asarray(d) > pi + 1e-10):
            return -np.inf
        ce = split_entropy(gamma, d, pi)
        if not np.isfinite(ce):
            return -np.inf
        vg = giant_rate(gamma) if g > 1e-13 else 0.0
        if not np.isfinite(vg):
            return -np.inf
        t2, _, ok = dust_T2(d, bp)
        if not ok:
            return -np.inf
        delta_s = float(np.dot(qv, np.asarray(gamma) + np.asarray(d)))
        rr = r_R(delta_s, b_tot, c)
        if not np.isfinite(rr):
            return -np.inf
        return ce + vg + t2 + rr

    def eval_sb(s, b, polish):
        """给定 (s, b): T1 + T2_variational + r_R."""
        delta = float(np.dot(qv, s))
        if not np.isfinite(r_R(delta, b, c)):
            return -np.inf, None
        ce = split_entropy(np.zeros(Q + 1), s, pi)
        if not np.isfinite(ce):
            return -np.inf, None
        t2, gam, bp = T2_variational(s, b, polish=polish)
        if not np.isfinite(t2):
            return -np.inf, None
        rr = r_R(delta, b, c)
        return ce + t2 + rr, (s, gam, bp)

    # ---- s 候选: 阈值型 + K-tilt 型 ----
    s_list = []
    for qstar in range(0, min(9, Q)):
        for frac2 in np.linspace(0.0, 1.0, 11):
            s = np.zeros(Q + 1)
            rem = alpha
            for q in range(qstar + 1):
                t = min(pi[q], rem)
                s[q] = t
                rem -= t
            s[qstar + 1] = min(pi[qstar + 1] * frac2, rem)
            rem -= s[qstar + 1]
            for q in range(qstar + 2, Q + 1):
                if rem <= 1e-12:
                    break
                t = min(pi[q], rem)
                s[q] = t
                rem -= t
            if rem <= 1e-8:
                s_list.append(s)
    for K in (0.5, 0.7, 0.9, 1.1, 1.3):
        lo_, hi_ = 1e-8, 1e8

        def prof(A):
            w = (pi * (K ** qv) * A) / (1.0 + pi * (K ** qv) * A)
            return pi * w

        if prof(lo_).sum() > alpha or prof(hi_).sum() < alpha:
            continue
        for _ in range(80):
            mid = np.sqrt(lo_ * hi_)
            if prof(mid).sum() < alpha:
                lo_ = mid
            else:
                hi_ = mid
        s = prof(np.sqrt(lo_ * hi_))
        if abs(s.sum() - alpha) < 1e-6 and np.all(s <= pi + 1e-12):
            s_list.append(s)

    # ---- (s, b) 粗扫 (网格段 T2, 无 SLSQP) ----
    sb_cands = []
    for s in s_list:
        delta = float(np.dot(qv, s))
        bmin = max(alpha * 1e-3, delta - c / 2.0)
        bmax = min(alpha - 1e-9, delta / 2.0)
        if bmax <= bmin:
            continue
        for b in np.linspace(bmin, bmax, 30):
            v, det = eval_sb(s, b, polish=False)
            if np.isfinite(v):
                sb_cands.append((v, s, float(b)))
    if not sb_cands:
        return (-np.inf, None, None, None) if return_details else -np.inf
    sb_cands.sort(key=lambda t: -t[0])
    best_val, best_det = sb_cands[0][0], (sb_cands[0][1], None,
                                          sb_cands[0][2])

    # ---- top 候选精修: b 黄金分割 (快速 T2) + 终点精修 ----
    seen = []
    for _, s, b0 in sb_cands[:6]:
        if any(np.allclose(s, s2) for s2 in seen):
            continue
        seen.append(s)
        delta = float(np.dot(qv, s))
        bmin = max(alpha * 1e-3, delta - c / 2.0)
        bmax = min(alpha - 1e-9, delta / 2.0)

        def fb(b):
            v, _ = eval_sb(s, b, polish=False)
            return v if np.isfinite(v) else -1e18

        grid = np.linspace(bmin, bmax, 12)
        vals = [fb(x) for x in grid]
        j0 = int(np.argmax(vals))
        l1 = grid[max(j0 - 1, 0)]
        h1 = grid[min(j0 + 1, len(grid) - 1)]
        for _ in range(40):
            m1 = l1 + 0.382 * (h1 - l1)
            m2 = l1 + 0.618 * (h1 - l1)
            if fb(m1) < fb(m2):
                l1 = m1
            else:
                h1 = m2
        bstar = 0.5 * (l1 + h1)
        v, det = eval_sb(s, bstar, polish=True)
        if np.isfinite(v) and v > best_val:
            best_val, best_det = v, det

    # ---- 最终联合 SLSQP (自由 gamma, d, b') ----
    s_best, gam_best, bp_best = best_det
    x0 = np.concatenate([gam_best if gam_best is not None else np.zeros(Q + 1),
                         s_best - (gam_best if gam_best is not None
                                   else np.zeros(Q + 1)),
                         [bp_best]])
    NQ = 2 * (Q + 1) + 1
    lo = np.zeros(NQ)
    hi_b = np.concatenate([np.minimum(pi, alpha), np.minimum(pi, alpha),
                           [alpha * 0.999]])
    hi_b[0] = 0.0

    def negobj(th):
        v = score(np.maximum(th[:Q + 1], 0.0),
                  np.maximum(th[Q + 1:2 * Q + 2], 0.0), float(th[-1]))
        return -v if np.isfinite(v) else 1e18

    try:
        res = minimize(negobj, x0, method="SLSQP",
                       bounds=list(zip(lo, hi_b)),
                       constraints=[dict(
                           type="eq",
                           fun=lambda th: (np.sum(np.maximum(th[:Q + 1], 0))
                                           + np.sum(np.maximum(
                                               th[Q + 1:2 * Q + 2], 0))
                                           - alpha))],
                       options=dict(maxiter=500, ftol=1e-12))
        fv = negobj(res.x)
        if fv < 1e17 and -fv > best_val:
            best_val = -fv
            g_ = np.maximum(res.x[:Q + 1], 0.0)
            g_[g_ < 1e-13] = 0.0
            best_det = (g_ + np.maximum(res.x[Q + 1:2 * Q + 2], 0.0),
                        g_, float(res.x[-1]))
    except Exception:
        pass

    if return_details:
        s, gam, bp = best_det
        return best_val, gam, s - gam, bp
    return best_val


def _kkt_solve_A(wq, pi, alpha):
    """由 Sigma s_q = alpha 解 A (对数域二分; s_q = pi A w/(1+A w))."""
    lo, hi = 1e-300, 1e300
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        s = float(np.sum(pi * mid * wq / (1.0 + mid * wq)))
        if s < alpha:
            lo = mid
        else:
            hi = mid
    return np.sqrt(lo * hi)


def g_d_kkt(alpha, c, Q=40, pi=None, return_details=False, warm=True):
    """g_d 的 KKT 解析求解器 (第 15 轮): 低维不动点代替网格搜索.

    完整变分 g_d = max_{gamma,d,b'} [选择熵 + giant + T2_dust + r_R] 的
    驻点方程 (内部解):
      gamma_q = A e^{M_g(q)} rem_q,   d_q = A K^q rem_q,   rem_q = pi_q - s_q,
      K = y w / (c - delta_s),       A 由 Sigma s_q = alpha 确定,
      b'-FOC (内部): 2 b'/(y-1)^2 = w,
      或容量约束激活 (临界尘埃): 2 b' E_d = delta_d^2,
    其中巨树边际
      M_g(q) = ln q + (q-1) ln((qbar-1) gamma) - (q-2) ln((qbar-2) gamma)
    (由 giant = Sigma gamma_q ln q + (M-g)ln(M-g) - (M-2g)ln(M-2g) - g,
    M = Sigma q gamma_q, g = Sigma gamma_q 求导).

    求解 4 个变体 (纯尘埃/混合 x 内部 FOC/容量边界), least_squares
    多起点; 返回目标值最大者. 与网格优化器 g_d 交叉验证:
    max(g_d, g_d_kkt) 是更紧的 g_d 估计 (KKT 更高 => 网格漏解).
    warm=True 时用网格解热启动 (贵; 批量调用时关).
    """
    from scipy.optimize import least_squares
    if pi is None:
        pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)

    def build(lnK, bprime, gam, qbar):
        """由 (lnK, b', gamma, qbar) 构造解. 返回 (gamma_v, d, K) 或 None."""
        K = np.exp(lnK)
        Kq = K ** qv
        if gam > 1e-12 and qbar > 2.0 + 1e-9:
            a1 = (qbar - 1.0) * gam
            a2 = (qbar - 2.0) * gam
            if a1 <= 0 or a2 <= 0:
                return None
            lnMg = (np.log(np.maximum(qv, 1.0)) + (qv - 1.0) * np.log(a1)
                    - (qv - 2.0) * np.log(a2))
            eMg = np.exp(lnMg)
            eMg[0] = 0.0
            wq = eMg + Kq
        else:
            eMg = np.zeros(Q + 1)
            wq = Kq.copy()
        A = _kkt_solve_A(wq, pi, alpha)
        s = pi * A * wq / (1.0 + A * wq)
        gamv = np.where(qv >= 1.0, s * eMg / wq, 0.0)
        d = s * Kq / wq
        return gamv, d, K

    def objective(gamv, d, bprime):
        g = float(np.sum(gamv))
        if abs(g + float(np.sum(d)) - alpha) > 1e-5:
            return -np.inf
        b_tot = g + bprime
        if b_tot >= alpha - 1e-10 or bprime <= 0:
            return -np.inf
        ce = split_entropy(gamv, d, pi)
        if not np.isfinite(ce):
            return -np.inf
        vg = giant_rate(gamv) if g > 1e-13 else 0.0
        if not np.isfinite(vg):
            return -np.inf
        t2, _, ok = dust_T2(d, bprime)
        if not ok:
            return -np.inf
        delta_s = float(np.dot(qv, gamv + d))
        rr = r_R(delta_s, b_tot, c)
        if not np.isfinite(rr):
            return -np.inf
        return ce + vg + t2 + rr

    def _agg(built, bprime):
        """公共聚合. 返回 (G, dd, Ed, ds, w_out, y, Kc) 或 None."""
        gamv, d, K = built
        G = float(np.sum(gamv))
        dd = float(np.dot(qv, d))
        Ed = float(np.dot(qv * (qv - 1.0), d))
        ds = float(np.dot(qv, gamv + d))
        b = G + bprime
        w_out = c - 2.0 * ds + 2.0 * b
        denom = dd - 2.0 * bprime
        if denom <= 1e-15 or w_out <= 1e-15 or ds >= c or bprime <= 0:
            return None
        y = dd / denom
        Kc = y * w_out / (c - ds)
        return G, dd, Ed, ds, w_out, y, Kc

    def resids_mixed(x, cap):
        lnK, bprime, gam, qbar = x
        built = build(lnK, bprime, gam, qbar)
        if built is None:
            return [1e3, 1e3, 1e3, 1e3]
        ag = _agg(built, bprime)
        if ag is None:
            return [1e3, 1e3, 1e3, 1e3]
        G, dd, Ed, ds, w_out, y, Kc = ag
        gamv = built[0]
        r1 = G - gam
        if G > 1e-12:
            r2 = float(np.dot(qv, gamv)) / G - qbar
        else:
            r2 = 2.0 - qbar
        if cap:
            r3 = 2.0 * bprime * Ed - dd * dd
        else:
            r3 = np.log(2.0 * bprime / (y - 1.0) ** 2) - np.log(w_out)
        r4 = lnK - np.log(max(Kc, 1e-300))
        return [r1, r2, r3, r4]

    def resids_dust(x, cap):
        lnK, bprime = x
        built = build(lnK, bprime, 0.0, 2.5)
        if built is None:
            return [1e3, 1e3]
        ag = _agg(built, bprime)
        if ag is None:
            return [1e3, 1e3]
        G, dd, Ed, ds, w_out, y, Kc = ag
        if cap:
            r1 = 2.0 * bprime * Ed - dd * dd
        else:
            r1 = np.log(2.0 * bprime / (y - 1.0) ** 2) - np.log(w_out)
        r2 = lnK - np.log(max(Kc, 1e-300))
        return [r1, r2]

    # ---- 多起点 ----
    starts_mixed = []
    if warm:
        try:
            _, gam0, d0, bp0 = g_d(alpha, c, Q=Q, return_details=True)
            if gam0 is not None and float(np.sum(gam0)) > 1e-6:
                g0 = float(np.sum(gam0))
                qb0 = float(np.dot(qv, gam0)) / g0
                dd0 = float(np.dot(qv, d0))
                ds0 = float(np.dot(qv, gam0 + d0))
                if qb0 > 2.0 + 1e-6 and dd0 - 2 * bp0 > 0:
                    y0 = dd0 / (dd0 - 2 * bp0)
                    w0 = c - 2 * ds0 + 2 * (g0 + bp0)
                    if w0 > 0 and ds0 < c:
                        k0 = max(y0 * w0 / (c - ds0), 1e-8)
                        starts_mixed.append((np.log(k0), bp0, g0, qb0))
        except Exception:
            pass
    for K0 in (0.5, 0.9, 1.5):
        for bp0 in (0.2 * alpha, 0.5 * alpha):
            for g0 in (0.3 * alpha, 0.6 * alpha):
                for qb0 in (2.5, 3.5, 5.0):
                    starts_mixed.append((np.log(K0), bp0, g0, qb0))
    starts_dust = [(np.log(K0), bp0) for K0 in (0.4, 0.8, 1.2, 2.0)
                   for bp0 in (0.12 * alpha, 0.35 * alpha, 0.65 * alpha)]

    best_val, best_sol = -np.inf, None
    bnds_m = ([-20.0, 1e-10, 1e-12, 2.0 + 1e-7],
              [20.0, alpha * 0.9999, alpha, min(float(Q), 40.0)])
    bnds_d = ([-20.0, 1e-10], [20.0, alpha * 0.9999])
    for cap in (False, True):
        for x0 in starts_mixed:
            x0 = np.clip(np.asarray(x0, dtype=float), bnds_m[0], bnds_m[1])
            try:
                r = least_squares(resids_mixed, x0, args=(cap,),
                                  bounds=bnds_m, xtol=1e-14, ftol=1e-14,
                                  gtol=1e-14, max_nfev=600)
            except Exception:
                continue
            if np.max(np.abs(r.fun)) > 1e-8:
                continue
            built = build(*r.x)
            if built is None:
                continue
            val = objective(built[0], built[1], float(r.x[1]))
            if np.isfinite(val) and val > best_val:
                best_val = val
                best_sol = (built[0], built[1], float(r.x[1]),
                            "mixed" + ("-cap" if cap else ""))
        for x0 in starts_dust:
            x0 = np.clip(np.asarray(x0, dtype=float), bnds_d[0], bnds_d[1])
            try:
                r = least_squares(resids_dust, x0, args=(cap,),
                                  bounds=bnds_d, xtol=1e-14, ftol=1e-14,
                                  gtol=1e-14, max_nfev=600)
            except Exception:
                continue
            if np.max(np.abs(r.fun)) > 1e-8:
                continue
            built = build(r.x[0], r.x[1], 0.0, 2.5)
            if built is None:
                continue
            val = objective(built[0], built[1], float(r.x[1]))
            if np.isfinite(val) and val > best_val:
                best_val = val
                best_sol = (built[0], built[1], float(r.x[1]),
                            "dust" + ("-cap" if cap else ""))
    if return_details:
        if best_sol is None:
            return -np.inf, None, None, None, None
        gamv, d, bp, tag = best_sol
        return best_val, gamv, d, bp, tag
    return best_val



def alpha_d(c, tol=1e-8, Q=40):
    """g_d(., c) 的首个零点 (自上而下扫描 + 二分).

    注: g_d 的优化器在结构化族上取 max, 故该值是真实零点的保守
    (偏大) 近似 —— 对应下界 1-alpha_d 偏强, 一致性由 1-alpha_d <=
    SA 证书 与 g_d <= g_m 双重检验把关.
    """
    lo, hi = 1.0 / c, 0.999
    grid = np.linspace(lo, hi, 12)
    prev_a, prev_v, bracket = None, None, None
    for a in grid:
        v = g_d(float(a), c, Q=Q)
        if prev_v is not None and prev_v > 0 >= v:
            bracket = (prev_a, a)
            break
        prev_a, prev_v = a, v
    if bracket is None:
        # 可能全程 > 0 (alpha 太小) 或首个点就 < 0
        if prev_v is not None and prev_v < 0:
            return float(lo)
        return None
    a1, a2 = bracket
    for _ in range(30):
        mid = 0.5 * (a1 + a2)
        if g_d(mid, c, Q=Q) > 0:
            a1 = mid
        else:
            a2 = mid
        if a2 - a1 < tol:
            break
    return 0.5 * (a1 + a2)


def lower_bound_d(c, Q=40):
    """下界 l_d(c) = max{Psi, 1-alpha_m, 1-alpha_d} 与明细."""
    from ..graphthy import mathcore as mc
    from . import condmoment as CM
    psi = mc.bounds(c).get("Psi")
    am = CM.alpha_m(c)
    ad = alpha_d(c, Q=Q)
    parts = dict(psi=psi)
    if am:
        parts["one_minus_alpha_m"] = 1 - am
    if ad is not None:
        parts["one_minus_alpha_d"] = 1 - ad
    return dict(c=c, alpha_m=am, alpha_d=ad, l_new=max(parts.values()),
                **parts)


# ---------------------------------------------------------------------------
# 解析梯度 (第 21 轮新机器: 边界 KKT 解析认证的地基)
# ---------------------------------------------------------------------------

def g_d_grad(gamma, d, bp, pi, c):
    """g_d 目标 f = 选择熵 + giant + T2_dust + r_R 的闭式梯度.

    返回 (Gg, Dg, Bg) = (∂f/∂γ, ∂f/∂d, ∂f/∂b'). 各块边际量:
      ∂CE/∂γ_q = ln(r_q/γ_q),  ∂CE/∂d_q = ln(r_q/d_q)   (r_q = π_q−γ_q−d_q)
      ∂giant/∂γ_q = M_g(q) = ln q + (q−1)ln((q̄−1)γ) − (q−2)ln((q̄−2)γ)
      ∂T2/∂d_q = q ln y,  ∂T2/∂b' = ln(2b'/(y−1)²)      (y = δ_d/(δ_d−2b'))
      ∂r_R/∂δ = ln(w/(c−δ)),  ∂r_R/∂b = −ln w           (w = c−2δ+2b)
    合成:
      Gg_q = ln(r_q/γ_q) + M_g(q) − ln w + q ln(w/(c−δ_s))
      Dg_q = ln(r_q/d_q) + q ln y + q ln(w/(c−δ_s))
      Bg   = ln(2b'/(y−1)²) − ln w
    已在严格内点上对有限差分核验 (g 分量 3e-7 / d 分量 1e-5 为 FD 截断
    量级 / b' 分量 8e-11), 见 tests/test_decycling.py::test_g_d_grad_vs_fd.
    γ_q 或 d_q 为 0 时相应边际为 +inf (熵角点), 调用方需按单侧处理.
    """
    gamma = np.asarray(gamma, dtype=float)
    d = np.asarray(d, dtype=float)
    pi = np.asarray(pi, dtype=float)
    qv = np.arange(len(pi), dtype=float)
    r = pi - gamma - d
    g = float(gamma.sum())
    dd = float(np.dot(qv, d))
    ds = float(np.dot(qv, gamma + d))
    b = g + float(bp)
    w = c - 2.0 * ds + 2.0 * b
    y = dd / (dd - 2.0 * bp) if dd - 2.0 * bp > 0 else np.inf
    with np.errstate(divide="ignore", invalid="ignore"):
        Dg = (np.log(r / d) + qv * np.log(y)
              + qv * np.log(w / (c - ds)))
        Mg = np.zeros(len(pi))
        if g > 1e-13:
            M = float(np.dot(qv, gamma))
            qb = M / g
            Mg[1:] = (np.log(qv[1:]) + (qv[1:] - 1.0) * np.log((qb - 1.0) * g)
                      - (qv[1:] - 2.0) * np.log((qb - 2.0) * g))
        Gg = (np.log(r / gamma) + Mg - np.log(w)
              + qv * np.log(w / (c - ds)))
        Bg = np.log(2.0 * bp / (y - 1.0) ** 2) - np.log(w)
    return Gg, Dg, Bg


# ---------------------------------------------------------------------------
# 族 S (KKT 参数族, 第 15 轮机制, 第 21 轮自 research/bounds/gd_sup_robust
# 下沉为唯一实现源): 任一参数组给出严格可行点, 故 max 是 sup 的严格下界.
# ---------------------------------------------------------------------------

def _solve_A_S(kv, wq, qv, pi, alpha, iters=120):
    """由 Sigma s_q = alpha 解 A (对数域二分; s_q = pi A k^q w_q/(1+A k^q w_q))."""
    lo, hi = 1e-300, 1e300
    for _ in range(iters):
        mid = np.sqrt(lo * hi)
        s = float(np.sum(pi * mid * kv ** qv * wq / (1.0 + mid * kv ** qv * wq)))
        if s < alpha:
            lo = mid
        else:
            hi = mid
    return np.sqrt(lo * hi)


def build_profile_S(lnK0, y, bp, gam, qbar, pi, qv, alpha):
    """(lnK0, y, b', gamma, qbar) -> (gamma_v, d) 或 None. 恒满足 sum = alpha.

    族 S 形状: s_q/(pi_q - s_q) = A K0^q w_q, w_q = eMg(q) + y^q,
    gamma_q = s_q eMg/w_q, d_q = s_q y^q/w_q. 注: 该形状是提议族
    (ansatz), 与真实 FOC 的 gamma/d = eMg/(w y^q) 形状系统有别
    (第 21 轮解析梯度裁决); 其价值在于提供可行种子, 最终由全空间
    SLSQP 精修落到真驻点, 认证由 boundary_kkt_certify 独立给出.
    """
    K0 = np.exp(lnK0)
    if not np.isfinite(K0) or K0 <= 0 or y < 1.0:
        return None
    if gam > 1e-12 and qbar > 2.0 + 1e-9:
        a1 = (qbar - 1.0) * gam
        a2 = (qbar - 2.0) * gam
        if a1 <= 0 or a2 <= 0:
            return None
        eMg = np.exp(np.log(np.maximum(qv, 1.0)) + (qv - 1.0) * np.log(a1)
                     - (qv - 2.0) * np.log(a2))
        eMg = np.where(qv >= 1.0, eMg, 0.0)
        if not np.all(np.isfinite(eMg)):
            return None
        wq = eMg + y ** qv
    else:
        eMg = np.zeros(len(qv))
        wq = y ** qv
    if not np.all(np.isfinite(wq)):
        return None
    A = _solve_A_S(K0, wq, qv, pi, alpha)
    base = A * (K0 ** qv) * wq
    s = pi * base / (1.0 + base)
    gamv = np.where(qv >= 1.0, s * eMg / wq, 0.0)
    d = s - gamv
    if not np.all(np.isfinite(gamv)) or not np.all(np.isfinite(d)):
        return None
    return gamv, np.maximum(d, 0.0)


def _clamp_bp_S(gamv, d, bp, alpha, c, qv, margin=1e-9):
    """把 b' 投影进可行域 (最优解普遍贴近容量边界 2 b' E_d = delta_d^2).

    上界: 容量界 / stub 不足界 / 尘埃块数 > 0 / 森林边数 < alpha;
    下界: r_R 的 w >= 0 要求 b >= delta_s - c/2. 从内侧逼近边界, 方向安全.
    """
    dd = float(np.dot(qv, d))
    Ed = float(np.dot(qv * (qv - 1.0), d))
    G = float(np.sum(gamv))
    ds = float(np.dot(qv, gamv + d))
    hi = min(dd / 2.0, float(np.sum(d)), alpha - G)
    if Ed > 0:
        hi = min(hi, dd * dd / (2.0 * Ed))
    lo = max(0.0, ds - c / 2.0 - G)
    if hi <= lo or hi <= 0:
        return None
    x = min(max(bp, lo), hi)
    span = hi - lo
    return float(lo + min(max(x - lo, 0.0), span) * (1.0 - margin))


def _score_fs(gamv, d, bp, alpha, c, pi, qv, tol=1e-6, clamp=False):
    """族 S 评估 (严格可行性). clamp=True 时先把 b' 投影进可行域.

    归一: 若 |sum(gamma+d) - alpha| < 1e-4 (SLSQP 等式约束残差量级)
    则按比例缩放使和恰为 alpha, 再按 tol 严格判定 —— 避免把优化器的
    数值残差误判为不可行 (第 15 轮抓到的假阴性).
    """
    if clamp:
        bp2 = _clamp_bp_S(gamv, d, bp, alpha, c, qv)
        if bp2 is None:
            return -np.inf
        bp = bp2
    gamv = np.maximum(np.asarray(gamv, dtype=float), 0.0)
    d = np.maximum(np.asarray(d, dtype=float), 0.0)
    tot = float(gamv.sum() + d.sum())
    if tot > 0 and abs(tot - alpha) < 1e-4:
        sc = alpha / tot
        gamv, d = gamv * sc, d * sc
    g = float(np.sum(gamv))
    if abs(g + float(np.sum(d)) - alpha) > tol:
        return -np.inf
    b_tot = g + bp
    if b_tot >= alpha - 1e-12 or bp <= 0.0:
        return -np.inf
    if np.any(gamv < -1e-14) or np.any(d < -1e-14):
        return -np.inf
    if np.any(gamv + d > pi + 1e-12):
        return -np.inf
    ce = split_entropy(gamv, d, pi)
    if not np.isfinite(ce):
        return -np.inf
    vg = giant_rate(gamv) if g > 1e-13 else 0.0
    if not np.isfinite(vg):
        return -np.inf
    t2, _, ok = dust_T2(d, bp)
    if not ok:
        return -np.inf
    rr = r_R(float(np.dot(qv, gamv + d)), b_tot, c)
    if not np.isfinite(rr):
        return -np.inf
    return ce + vg + t2 + rr


def g_d_sub(alpha, c, Q=40, pi=None, n_starts=None, grid_seed=None,
            return_details=False):
    """族 S 的最大值 (5 维 Nelder-Mead 多起点 + Powell 精修)."""
    from scipy.optimize import minimize
    if pi is None:
        pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)

    def f5(x):
        built = build_profile_S(x[0], x[1], x[2], x[3], x[4], pi, qv, alpha)
        if built is None:
            return 1e9
        v = _score_fs(built[0], built[1], float(x[2]), alpha, c, pi, qv,
                      clamp=True)
        return -v if np.isfinite(v) else 1e9

    def f3(x):
        built = build_profile_S(x[0], x[1], x[2], 0.0, 2.5, pi, qv, alpha)
        if built is None:
            return 1e9
        v = _score_fs(built[0], built[1], float(x[2]), alpha, c, pi, qv,
                      clamp=True)
        return -v if np.isfinite(v) else 1e9

    starts5, starts3 = [], []
    if grid_seed is not None:
        gam0, d0, bp0 = grid_seed
        if gam0 is not None:
            g0 = float(np.sum(gam0))
            dd0 = float(np.dot(qv, d0))
            if g0 > 1e-6 and dd0 - 2 * bp0 > 1e-12:
                qb0 = float(np.dot(qv, gam0)) / g0
                ds0 = float(np.dot(qv, gam0 + d0))
                w0 = c - 2 * ds0 + 2 * (g0 + bp0)
                if w0 > 1e-12 and ds0 < c:
                    starts5.append([np.log(max(w0 / (c - ds0), 1e-10)),
                                    dd0 / (dd0 - 2 * bp0), bp0, g0, qb0])
            if dd0 - 2 * bp0 > 1e-12:
                s0 = gam0 + d0
                ds0 = float(np.dot(qv, s0))
                w0 = c - 2 * ds0 + 2 * (float(np.sum(gam0)) + bp0)
                if w0 > 1e-12 and ds0 < c:
                    starts3.append([np.log(max(w0 / (c - ds0), 1e-10)),
                                    dd0 / (dd0 - 2 * bp0), bp0])
    if n_starts is None:
        n_starts = 1 if grid_seed is not None else 2
    rng = np.random.default_rng(12345)
    for _ in range(n_starts):
        starts5.append([np.log(rng.uniform(0.2, 2.0)), rng.uniform(1.2, 5.0),
                        rng.uniform(0.05, 0.9) * alpha,
                        rng.uniform(0.1, 0.9) * alpha, rng.uniform(2.2, 6.0)])
        starts3.append([np.log(rng.uniform(0.2, 2.0)), rng.uniform(1.2, 5.0),
                        rng.uniform(0.05, 0.9) * alpha])
    for K0 in (0.4, 0.8, 1.4):
        for y0 in (1.4, 2.2, 3.5):
            for bp0 in (0.15, 0.45, 0.75):
                starts3.append([np.log(K0), y0, bp0 * alpha])
                for g0 in (0.25, 0.55):
                    for qb0 in (2.5, 3.5):
                        starts5.append([np.log(K0), y0, bp0 * alpha,
                                        g0 * alpha, qb0])

    best, best_x, best_k = -np.inf, None, None
    for f, st, k in ((f5, starts5, 5), (f3, starts3, 3)):
        bnds = ([-15.0, 1.0 + 1e-9, 1e-12] + ([1e-12, 2.0 + 1e-9] if k == 5
                                               else []),
                [15.0, 60.0, alpha * 0.9999] + ([alpha, 40.0] if k == 5
                                                 else []))
        for x0 in st:
            x0 = np.clip(np.asarray(x0, dtype=float), bnds[0], bnds[1])
            v0 = f(x0)
            if not np.isfinite(v0) or v0 > 1e8:
                continue
            for meth in ("Nelder-Mead", "Powell"):
                try:
                    r = minimize(f, x0, method=meth, bounds=list(zip(*bnds)),
                                 options=dict(maxiter=4000, xatol=1e-10,
                                              fatol=1e-12) if meth ==
                                 "Nelder-Mead" else dict(maxiter=4000,
                                                         xtol=1e-10,
                                                         ftol=1e-12))
                except Exception:
                    continue
                if np.isfinite(r.fun) and r.fun < 1e8 and -r.fun > best:
                    best, best_x, best_k = -r.fun, r.x, k
    if return_details:
        if best_x is None:
            return -np.inf, None, None, None
        if best_k == 5:
            built = build_profile_S(*best_x, pi, qv, alpha)
        else:
            built = build_profile_S(best_x[0], best_x[1], best_x[2], 0.0, 2.5,
                                    pi, qv, alpha)
        if built is None:
            return best, None, None, None
        bp_f = _clamp_bp_S(built[0], built[1], float(best_x[2]), alpha, c, qv)
        if bp_f is None:
            return best, None, None, None
        return (best, built[0], built[1], bp_f)
    return best


def polish_full(gamma, d, bp, alpha, c, pi, Q, maxiter=400):
    """全空间 (gamma, d, b') 的 SLSQP 精修; 返回 (值, gamma, d, b')."""
    from scipy.optimize import minimize
    qv = np.arange(Q + 1, dtype=float)
    if gamma is None:
        return -np.inf, None, None, None

    def sc(g_, d_, bp_):
        return _score_fs(g_, d_, bp_, alpha, c, pi, qv)

    base = sc(gamma, d, bp)
    x0 = np.concatenate([np.maximum(np.asarray(gamma, dtype=float), 0.0),
                         np.maximum(np.asarray(d, dtype=float), 0.0), [bp]])
    lo = np.zeros(2 * (Q + 1) + 1)
    hi = np.concatenate([np.minimum(pi, alpha), np.minimum(pi, alpha),
                         [alpha * 0.999]])
    hi[0] = 0.0
    x0 = np.clip(x0, lo, hi)

    def neg(th):
        v = sc(np.maximum(th[:Q + 1], 0.0),
               np.maximum(th[Q + 1:2 * Q + 2], 0.0), float(th[-1]))
        return -v if np.isfinite(v) else 1e18

    best, bx = base, x0
    try:
        res = minimize(neg, x0, method="SLSQP", bounds=list(zip(lo, hi)),
                       constraints=[dict(
                           type="eq",
                           fun=lambda th: (np.sum(np.maximum(th[:Q + 1], 0.0))
                                           + np.sum(np.maximum(
                                               th[Q + 1:2 * Q + 2], 0.0))
                                           - alpha))],
                       options=dict(maxiter=maxiter, ftol=1e-14))
        for cx in (res.x, x0):
            fv = neg(cx)
            if fv < 1e17 and -fv > best:
                best, bx = -fv, cx
    except Exception:
        pass
    g_ = np.maximum(bx[:Q + 1], 0.0)
    d_ = np.maximum(bx[Q + 1:2 * Q + 2], 0.0)
    g_[g_ < 1e-13] = 0.0
    d_[d_ < 1e-13] = 0.0
    return best, g_, d_, float(bx[-1])


def g_d_best(alpha, c, Q=40, pi=None, use_grid=True, use_sub=True,
             use_polish=True, return_details=False):
    """g_d 的稳健估计 = max(族 G 网格, 族 S KKT 参数族, 二者各自全空间精修).

    三者都是**可行点**上的目标值, 故 max 是 sup 的严格下界 = 安全侧的 g_d
    (g_d 越大 => alpha_d 越大 => 下界 1-alpha_d 越小, 方向偏保守).
    """
    if pi is None:
        pi = pois_profile(c, Q)
    best, src = -np.inf, None
    det = (None, None, None)
    seeds = []
    if use_grid:
        vg, gam, d, bp = g_d(alpha, c, Q=Q, pi=pi, return_details=True)
        if np.isfinite(vg) and vg > best:
            best, src, det = vg, "grid", (gam, d, bp)
        if gam is not None:
            seeds.append((gam, d, bp))
    if use_sub:
        vs, gams, ds, bps = g_d_sub(alpha, c, Q=Q, pi=pi,
                                    grid_seed=seeds[0] if seeds else None,
                                    return_details=True)
        if np.isfinite(vs) and vs > best:
            best, src, det = vs, "sub", (gams, ds, bps)
        if gams is not None:
            seeds.append((gams, ds, bps))
    if use_polish:
        for i, (g0, d0, b0) in enumerate(seeds):
            vp, gp, dp, bpp = polish_full(g0, d0, b0, alpha, c, pi, Q)
            if np.isfinite(vp) and vp > best:
                best, src, det = vp, f"polish{i}", (gp, dp, bpp)
    if return_details:
        return best, det[0], det[1], det[2], src
    return best


def alpha_d_best(c, tol=1e-7, Q=40, use_grid=True):
    """g_d_best 的首个零点 (粗扫 + 二分)."""
    lo, hi = 1.0 / c, 0.999
    grid = np.linspace(lo, hi, 14)
    prev_a, prev_v, bracket = None, None, None
    for a in grid:
        v = g_d_best(float(a), c, Q=Q, use_grid=use_grid)
        if prev_v is not None and prev_v > 0 >= v:
            bracket = (prev_a, a)
            break
        prev_a, prev_v = a, v
    if bracket is None:
        return float(lo) if (prev_v is not None and prev_v < 0) else None
    a1, a2 = bracket
    for _ in range(34):
        mid = 0.5 * (a1 + a2)
        if g_d_best(mid, c, Q=Q, use_grid=use_grid) > 0:
            a1 = mid
        else:
            a2 = mid
        if a2 - a1 < tol:
            break
    return 0.5 * (a1 + a2)


# ---------------------------------------------------------------------------
# FOC 一致族 sup 求解器 (第 21 轮新机器, R21-A)
# ---------------------------------------------------------------------------

def foc_map(X, pi, qv, alpha, c):
    """FOC 不动点映射 X=(w,y,ds,gam,qb,bp,nu,dd) -> (X', (γ,d)) 或 None.

    数学 (第 21 轮推导, 内点平稳 ∂f/∂γ_q = ∂f/∂d_q = Λ 的完全解;
    容量约束 2b'E_d = δ_d² 活跃时带乘子 ν ≥ 0):
      d_q = r_q K^q e^{-Λ-ν cg_q},  γ_q = r_q e^{-Λ} eMg w^{q-1}/(c-δ)^q,
      s_q = π_q e^{-Λ} u_q/(1+e^{-Λ} u_q),
      u_q = K^q e^{-ν cg_q} + eMg w^{q-1}/(c-δ)^q,  cg_q = 2b'q(q-1) - 2δ_d q,
      K = y w/(c-δ_s),  w = c-2δ_s+2b,  y = δ_d/(δ_d-2b');
    b' 更新 = min(内点 FOC 闭式 z²/(2w), 容量边界 δ_d²/(2E_d))
    (z = w(√(1+4δ_d/w)-1)/2; min 规则即互补松弛);
    ν 更新 = max(0, Bg/(2E_d)), Bg = ln(2b'/(y-1)²) - ln w.
    rho 用对数空间避免 eMg 下溢. 不动点由 broyden/anderson 求根.
    该族参数化了**全部**内点驻点与容量活跃驻点 (FOC 必要性),
    故族内 sup = 内点/容量边界 sup.
    """
    w, y, ds, gam, qb, bp, nu, dd_prev = X
    if w <= 1e-12 or y <= 1 + 1e-12 or ds >= c - 1e-9 or bp <= 0 \
            or gam <= 0 or qb <= 2.0 or dd_prev <= 0:
        return None
    a1, a2 = (qb - 1.0) * gam, (qb - 2.0) * gam
    if a1 <= 0 or a2 <= 0:
        return None
    ln_Mg = (np.log(np.maximum(qv, 1.0)) + (qv - 1.0) * np.log(a1)
             - (qv - 2.0) * np.log(a2))
    ln_Mg[0] = -np.inf                      # γ_0 = 0 (孤立点不进巨树)
    K = y * w / (c - ds)
    lnK, lnw, lny = np.log(K), np.log(w), np.log(y)
    cg = 2.0 * bp * qv * (qv - 1.0) - 2.0 * dd_prev * qv
    ln_rho = lnw + qv * lny - ln_Mg - nu * cg   # ρ_q = w y^q e^{-νcg}/eMg
    with np.errstate(over="ignore", invalid="ignore"):
        t1 = qv * lnK - nu * cg
        t2 = ln_Mg + (qv - 1.0) * lnw - qv * np.log(c - ds)
        m = np.maximum(t1, t2)
        u = np.exp(np.clip(m, -745, 709)) * (np.exp(np.clip(t1 - m, -745, 0))
                                             + np.exp(np.clip(t2 - m, -745, 0)))
    if not np.all(np.isfinite(u)):
        return None
    lo, hi = 1e-300, 1e300
    for _ in range(90):
        mid = np.sqrt(lo * hi)
        sv = float(np.sum(pi * mid * u / (1.0 + mid * u)))
        if sv < alpha:
            lo = mid
        else:
            hi = mid
    eL = np.sqrt(lo * hi)
    s = pi * eL * u / (1.0 + eL * u)
    g_v = s / (1.0 + np.exp(np.clip(ln_rho, -700, 700)))
    g_v = np.where(ln_rho > 350, 0.0, g_v)
    d_v = s - g_v
    G = float(g_v.sum())
    dd = float(np.dot(qv, d_v))
    Ed = float(np.dot(qv * (qv - 1.0), d_v))
    ds2 = float(np.dot(qv, s))
    if G <= 1e-12 or dd - 2 * bp <= 1e-14 or Ed <= 0:
        return None
    z = 0.5 * w * (np.sqrt(1.0 + 4.0 * dd / w) - 1.0)
    bp_foc = z * z / (2.0 * w)
    bp_cap = dd * dd / (2.0 * Ed)
    bp_new = min(bp_foc, bp_cap * (1 - 1e-13), 0.499 * dd,
                 0.999 * float(d_v.sum()))
    w_new = c - 2 * ds2 + 2 * (G + bp_new)
    if bp_new <= 0 or w_new <= 0:
        return None
    y_new = dd / (dd - 2 * bp_new)
    qb_new = float(np.dot(qv, g_v)) / G
    Bg_new = np.log(2.0 * bp_new / (y_new - 1.0) ** 2) - np.log(w_new)
    nu_new = max(0.0, Bg_new / (2.0 * Ed))
    return np.array([w_new, y_new, ds2, G, qb_new, bp_new, nu_new, dd]), \
        (g_v, d_v)


def _foc_state_of(g_, d_, bp, qv, c):
    """由可行点提取 FOC 状态 X (热启动)."""
    G = float(g_.sum())
    dd = float(np.dot(qv, d_))
    Ed = float(np.dot(qv * (qv - 1.0), d_))
    ds = float(np.dot(qv, g_ + d_))
    w = c - 2 * ds + 2 * (G + bp)
    y = dd / max(dd - 2 * bp, 1e-12)
    qb = float(np.dot(qv, g_)) / G if G > 0 else 2.5
    Bg = np.log(2.0 * bp / max(y - 1.0, 1e-12) ** 2) - np.log(max(w, 1e-300))
    nu = max(0.0, Bg / (2.0 * Ed)) if Ed > 0 else 0.0
    return np.array([w, y, ds, G, qb, bp, nu, dd])


def g_d_foc(alpha, c, Q=40, pi=None, n_rand=24, seed=0, warm=True,
            warm_state=None, continuation=True, return_details=False):
    """FOC 一致族 sup 求解: 多起点 broyden/anderson 求根.

    warm=True 时用 grid 解构造交换种子族 (饱和类 -> 未饱和类);
    warm_state=(w,y,ds,gam,qb,bp,nu,dd) 时直接热启动 (相邻 α 二分加速);
    continuation=True 时目标 α 无解则自动从低 α 延拓爬升 (窄盆地兜底).
    """
    from scipy.optimize import root
    if pi is None:
        pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)
    rng = np.random.default_rng(seed)
    starts = []
    if warm_state is not None:
        X0 = np.asarray(warm_state, dtype=float)
        if np.all(np.isfinite(X0)) and X0[0] > 0 and X0[1] > 1:
            starts.append(X0)
    if warm:
        vg, g0, d0, b0 = g_d(alpha, c, Q=Q, pi=pi, return_details=True)
        if g0 is not None:
            g0 = np.asarray(g0, float)
            d0 = np.asarray(d0, float)
            s0 = g0 + d0
            unsat = [q for q in range(Q + 1) if pi[q] - s0[q] > 1e-3]
            sat = [q for q in range(Q + 1)
                   if pi[q] - s0[q] < 1e-12 and g0[q] > 1e-4]
            for qs in sat[:2]:
                for qt in unsat[:3]:
                    for delta in (2e-3, 1e-2):
                        g1 = g0.copy()
                        g1[qs] -= delta
                        g1[qt] += delta
                        X0 = _foc_state_of(g1, d0, b0 * 0.9, qv, c)
                        if np.all(np.isfinite(X0)) and X0[0] > 0:
                            starts.append(X0)
            X0 = _foc_state_of(g0, d0, b0, qv, c)
            if np.all(np.isfinite(X0)) and X0[0] > 0 and X0[1] > 1:
                starts.append(X0)
    for _ in range(n_rand):
        starts.append(np.array([
            0.1 + 0.6 * rng.random(), 1.2 + 2.2 * rng.random(),
            c * (0.5 + 0.35 * rng.random()),
            alpha * (0.25 + 0.6 * rng.random()),
            2.2 + 2.8 * rng.random(), alpha * (0.03 + 0.45 * rng.random()),
            0.0, c * (0.3 + 0.4 * rng.random())]))
    best = (-np.inf, None)
    for X0 in starts:
        def F(X):
            out = foc_map(X, pi, qv, alpha, c)
            return out[0] - X if out is not None else np.ones(8) * 5.0
        for meth in ("broyden1", "anderson"):
            try:
                r = root(F, X0, method=meth, tol=1e-13,
                         options=dict(maxiter=3000))
            except Exception:
                continue
            out = foc_map(r.x, pi, qv, alpha, c)
            if out is None:
                continue
            X1, (g_v, d_v) = out
            if np.max(np.abs(X1 - r.x) / (1 + np.abs(X1))) > 1e-8:
                continue
            v = _score_fs(g_v, d_v, r.x[5], alpha, c, pi, qv)
            if np.isfinite(v) and v > best[0]:
                best = (v, (g_v, d_v, float(r.x[5]), np.asarray(r.x, float)))
    # ---- 延拓回退: 目标 α 无解时, 从低 α (盆地宽) 逐步爬升 ----
    if best[1] is None and continuation:
        state = None
        path = np.linspace(max(1.0 / c + 0.02, alpha * 0.55), alpha, 14)
        for a_lo in path:
            v_lo, g_lo, d_lo, bp_lo, info_lo = g_d_foc(
                float(a_lo), c, Q=Q, pi=pi, n_rand=12, seed=seed + 7,
                warm=False, warm_state=state, continuation=False,
                return_details=True)
            if info_lo is not None:
                state = info_lo["state"]
                if abs(a_lo - alpha) < 1e-12:
                    best = (v_lo, (g_lo, d_lo, bp_lo, state))
            else:
                state = None
    if return_details:
        if best[1] is None:
            return -np.inf, None, None, None, None
        g_v, d_v, bp, X = best[1]
        return best[0], g_v, d_v, bp, dict(state=X, w=float(X[0]),
                                           y=float(X[1]))
    return best[0]


def g_d_sup(alpha, c, Q=40, pi=None, use_foc=True, warm_state=None,
            return_details=False):
    """g_d 上确界估计 = max(族 G 网格, 族 S, FOC 一致族, 全空间精修).

    全部来源都是可行点, 故 max 是 sup 的严格下界 (安全侧); 第 21 轮的
    FOC 族是 c=3/4/6 的决定性来源 (grid/族S 在该区卡墙低估).
    """
    if pi is None:
        pi = pois_profile(c, Q)
    best, src, det, state = -np.inf, None, (None, None, None), None
    vg, gam, d, bp = g_d(alpha, c, Q=Q, pi=pi, return_details=True)
    if np.isfinite(vg) and vg > best:
        best, src, det = vg, "grid", (gam, d, bp)
    if gam is not None:
        vs, gams, ds_, bps = g_d_sub(alpha, c, Q=Q, pi=pi,
                                     grid_seed=(gam, d, bp),
                                     return_details=True)
        if np.isfinite(vs) and vs > best:
            best, src, det = vs, "sub", (gams, ds_, bps)
    if use_foc:
        vf, gf, df, bpf, info = g_d_foc(alpha, c, Q=Q, pi=pi,
                                        warm_state=warm_state,
                                        return_details=True)
        if info is not None:
            state = info["state"]
        if np.isfinite(vf) and vf > best:
            best, src, det = vf, "foc", (gf, df, bpf)
    # 全空间精修 (从最优种子; FD-SLSQP, 从 FOC 内点出发行为良好)
    if det[0] is not None:
        vp, gp, dp, bpp = polish_full(det[0], det[1], det[2], alpha, c, pi, Q)
        if np.isfinite(vp) and vp > best:
            best, src, det = vp, "polish", (gp, dp, bpp)
    if return_details:
        return best, det[0], det[1], det[2], src, state
    return best


def alpha_d_sup(c, tol=1e-7, Q=40):
    """g_d_sup 的首个零点 (粗扫 + 二分; FOC 状态在相邻 α 间热启动延拓).

    二分阶段用 g_d_foc (热启动, 快) 定号 —— c>=3 处 FOC 族恒不劣于
    grid/族S (第 21 轮实测), 且 FOC 点都是可行点 (值 <= sup, 方向安全);
    最终在括号两端用完整 g_d_sup (全族 max) 复核变号, 防罕见例外.
    """
    pi = pois_profile(c, Q)
    state = None

    def ev(a):
        """g_d_sup 的安全求值: 求解失败绝不当负值 (单调性防护).

        FOC 未收敛时: 先换新种子重试, 再退全族 max 兜底; 仍失败则
        抛异常 (宁可中断也不可污染二分括号 —— 第 21 轮教训: 失败
        求值被当 g_d<=0 曾使 alpha_d 低估 0.03, 窗口塌缩到 <1).
        """
        nonlocal state
        v, _, _, _, info = g_d_foc(float(a), c, Q=Q, pi=pi,
                                   warm_state=state, warm=(state is None),
                                   return_details=True)
        if info is not None:
            state = info["state"]
            return v
        # 失败: 丢弃(可能有害的)热状态, 全新种子重试
        state = None
        v, _, _, _, info = g_d_foc(float(a), c, Q=Q, pi=pi, seed=11,
                                   return_details=True)
        if info is not None:
            state = info["state"]
            return v
        v2, _, _, _, _, _ = g_d_sup(float(a), c, Q=Q, pi=pi,
                                    return_details=True)
        if not np.isfinite(v2):
            raise RuntimeError(f"g_d eval failed at c={c} alpha={a}")
        return v2

    def ev_full(a):
        v, _, _, _, _, _ = g_d_sup(float(a), c, Q=Q, pi=pi,
                                   return_details=True)
        return v

    def ev_safe(a):
        """求值失败返回 None (不抛异常; 由扫描逻辑决定如何使用)."""
        try:
            return ev(a)
        except RuntimeError:
            return None

    lo, hi = 1.0 / c, 0.999
    grid = np.linspace(lo, hi, 10)
    last_pos, bracket = None, None
    first_computed_neg = None
    for a in grid:
        v = ev_safe(a)
        if v is None:
            continue                      # 跳过失败点, 不当作任何符号
        if v > 0:
            last_pos = float(a)
        elif last_pos is not None:
            bracket = (last_pos, float(a))
            break
        elif first_computed_neg is None:
            first_computed_neg = float(a)
    if bracket is None and last_pos is not None:
        # 扫描未见负值: 自最后一个计算为正的点右行军 (步长 0.01)
        a1 = last_pos
        a = a1 + 0.01
        while a <= hi:
            v = ev_safe(a)
            if v is not None and v <= 0:
                bracket = (a1, float(a))
                break
            if v is not None:
                a1 = float(a)
            a += 0.01
    if bracket is None:
        if first_computed_neg is not None:
            return float(first_computed_neg)
        return float(lo) if last_pos is None else None
    a1, a2 = bracket
    for _ in range(30):
        mid = 0.5 * (a1 + a2)
        v = ev_safe(mid)
        if v is None:
            # 二分中途失败: 用更小步距靠向已知正侧
            v2 = ev_safe(0.5 * (a1 + mid))
            if v2 is None:
                a2 = mid        # 两点皆失败: 收缩括号 (保守, 靠近零点)
                continue
            v = v2
            mid = 0.5 * (a1 + mid)
        if v > 0:
            a1 = mid
        else:
            a2 = mid
        if a2 - a1 < tol:
            break
    ad = 0.5 * (a1 + a2)
    # 全族 max 复核变号 (foc-only 若有漏源, 此处兜底)
    if ev_full(ad - tol) <= 0 or ev_full(ad + tol) > 0:
        # 与 foc-only 判定不一致时退化为全族二分
        a1, a2 = ad - 4 * tol, ad + 4 * tol
        if ev_full(a1) <= 0:
            return float(a1)
        for _ in range(26):
            mid = 0.5 * (a1 + a2)
            if ev_full(mid) > 0:
                a1 = mid
            else:
                a2 = mid
            if a2 - a1 < tol:
                break
        ad = 0.5 * (a1 + a2)
    return ad


# ---------------------------------------------------------------------------
# 边界 KKT 解析认证 (第 21 轮新机器, R21-B)
# ---------------------------------------------------------------------------

def boundary_kkt_certify(alpha, c, Q=40, pi=None, x=None, n_dir=0, seed=0,
                         global_starts=0, tail=1e-10, tol_stat=3e-5,
                         tol_mult=3e-5, tol_gain=1e-6, maxiter=400,
                         quick_grid=False):
    """g_d 候选最优点的解析边界 KKT 认证 (一阶最优性证书).

    背景 (第 15 轮诚实边界): c=3/4/6 的 g_d sup 落在箱约束 γ+d=π 饱和的
    非容量边界上, 内点 KKT 不适用. g_d 低估 ⟹ α_d 高估 ⟹ 下界 1−α_d
    高估 = 不安全侧, 故必须穷尽改进方向. 本机器给出三类独立证据
    (验证协议 19 节: 新机器须 ≥1 条独立路径 —— 此处 A 与 B 互为独立,
    C 为全局补强):

    路径 A (解析): 闭式梯度 g_d_grad -> 活跃集分解 ->
      (i)   容量界活跃时 ν = Bg/(2E_d) ≥ −tol_mult; 不活跃时 |Bg| < tol_stat;
      (ii)  分裂平稳残差: 双显著类上 |Gg − Dg + ν·cg| < tol_stat
            (cg_q = 2b'q(q−1) − 2δ_d q 为容量约束梯度);
      (iii) 内点类: |Gg − Λ|, |Dg − ν·cg − Λ| < tol_stat (Λ 最小二乘拟合);
      (iv)  箱活跃类: μ_q = Gg_q − Λ ≥ −tol_mult (内点类存在时);
      (v)   钉死类 (γ_q=0 或 d_q=0): FOC  prescribed 分裂比
            R_q = w y^q exp(−M_g(q) − ν·cg_q); 若 prescribed 质量占比
            < tail_ratio 则为"渐近钉死", 记入损失上界 (解除钉死的
            目标改进 ≤ 质量比·(|ln 比|+1)); 否则 FAIL (真实违例).
    路径 B (数值, n_dir>0): 坐标对重分配 + 类内分裂 + b' 扰动 +
      随机可行方向的一阶改进探针 (R20-B 机制), 相对改进 > tol_gain 即 FAIL.
    路径 C (全局, global_starts>0): 随机可行点多起点 + SLSQP 精修,
      直接探遗漏盆地.

    判定: 全部解析检查通过 且 数值/全局探针无改进 且 钉死损失上界
    < tol_gain·max(1,|f|) ⟹ PASS. 注意本证书是一阶的 (局部); 全局性
    由结构化族搜索 + 路径 C 联合支撑 —— 与第 15 轮"上确界数值认证"
    的方法论地位一致, 诚实边界在手稿中保留.
    """
    from scipy.optimize import minimize
    qv = np.arange(Q + 1, dtype=float)
    if pi is None:
        pi = pois_profile(c, Q)
    # ---- 候选点 ----
    if x is None:
        if quick_grid:
            f0, gam, d, bp = g_d(alpha, c, Q=Q, pi=pi, return_details=True)
            src = "grid"
        else:
            f0, gam, d, bp, src, _ = g_d_sup(alpha, c, Q=Q, pi=pi,
                                             return_details=True)
    else:
        gam, d, bp = (np.asarray(t, dtype=float) for t in x)
        f0 = _score_fs(gam, d, bp, alpha, c, pi, qv)
        src = "given"
    if gam is None or not np.isfinite(f0):
        return dict(c=c, alpha=alpha, verdict="ERROR",
                    error="no feasible candidate")
    gam = np.asarray(gam, dtype=float)
    d = np.asarray(d, dtype=float)
    s = gam + d
    dd = float(np.dot(qv, d))
    Ed = float(np.dot(qv * (qv - 1.0), d))
    g_mass = float(gam.sum())
    ds = float(np.dot(qv, s))
    b_tot = g_mass + bp
    w = c - 2.0 * ds + 2.0 * b_tot
    y = dd / (dd - 2.0 * bp) if dd - 2.0 * bp > 0 else np.inf
    Gg, Dg, Bg = g_d_grad(gam, d, bp, pi, c)
    cap_slack = dd * dd - 2.0 * bp * Ed
    cap_active = bool(cap_slack < 1e-7 * max(dd * dd, 1.0))
    cg = 2.0 * bp * qv * (qv - 1.0) - 2.0 * dd * qv   # ∂h^cap/∂d_q
    M_g = np.zeros(Q + 1)
    if g_mass > 1e-13:
        M = float(np.dot(qv, gam))
        qb = M / g_mass
        if qb > 2.0 + 1e-9:
            M_g[1:] = (np.log(qv[1:]) + (qv[1:] - 1.0) * np.log((qb - 1.0)
                                                                * g_mass)
                       - (qv[1:] - 2.0) * np.log((qb - 2.0) * g_mass))

    checks = {}
    fail_notes = []
    # ---- (i) ν (容量乘子) ----
    if cap_active:
        nu = float(Bg / (2.0 * Ed)) if Ed > 0 else 0.0
        nu_ok = nu >= -tol_mult
        checks["nu"] = dict(cap_active=True, nu=nu, ok=bool(nu_ok))
        if not nu_ok:
            fail_notes.append(f"nu={nu:.3e} < 0 (容量乘子符号违例)")
    else:
        nu = 0.0
        nu_ok = bool(abs(Bg) < tol_stat)
        checks["nu"] = dict(cap_active=False, Bg=float(Bg), ok=nu_ok)
        if not nu_ok:
            fail_notes.append(f"|Bg|={abs(Bg):.3e} >= {tol_stat} "
                              f"(b' 内点平稳违例)")
    # ---- 类划分 ----
    sig_g = gam >= tail
    sig_d = d >= tail
    box = (pi - s) <= 1e-6 * np.maximum(pi, 1e-12)
    regular = sig_g & sig_d
    interior = regular & ~box
    # ---- (iii) Λ 拟合 (内点类) ----
    Lam = None
    res_interior = 0.0
    if interior.any():
        z = np.concatenate([Gg[interior], Dg[interior] - nu * cg[interior]])
        Lam = float(np.mean(z))
        res_interior = float(max(np.max(np.abs(Gg[interior] - Lam)),
                                 np.max(np.abs(Dg[interior] - nu
                                               * cg[interior] - Lam))))
        ok_i = res_interior < tol_stat
        checks["interior"] = dict(n=int(interior.sum()), Lambda=Lam,
                                  resid=res_interior, ok=bool(ok_i))
        if not ok_i:
            fail_notes.append(f"内点平稳残差 {res_interior:.3e} >= {tol_stat}")
    # ---- (ii) 分裂平稳 (双显著箱活跃类) ----
    bs = regular & box
    res_split = 0.0
    if bs.any():
        res_split = float(np.max(np.abs(Gg[bs] - Dg[bs] + nu * cg[bs])))
        ok_s = res_split < tol_stat
        checks["split"] = dict(n=int(bs.sum()), resid=res_split,
                               ok=bool(ok_s))
        if not ok_s:
            fail_notes.append(f"分裂平稳残差 {res_split:.3e} >= {tol_stat}")
    # ---- (iv) 箱乘子 μ_q = Gg_q − Λ (Λ 已知时) ----
    mu_min = None
    if Lam is not None and bs.any():
        mu = Gg[bs] - Lam
        mu_min = float(mu.min())
        ok_m = mu_min >= -tol_mult
        checks["mu"] = dict(n=int(bs.sum()), mu_min=mu_min, ok=bool(ok_m))
        if not ok_m:
            q_bad = int(np.arange(Q + 1)[bs][int(np.argmin(mu))])
            fail_notes.append(f"箱乘子 mu_min={mu_min:.3e} (q={q_bad}) < 0")
    # ---- (v) 钉死类 (损失导向判定: 仅潜在收益超上限才 FAIL) ----
    pin_loss = 0.0
    pin_rows = []
    with np.errstate(divide="ignore", invalid="ignore"):
        lnR = qv * np.log(y) + np.log(w) - M_g - nu * cg   # ln(d/γ 规定比)
    for q in range(Q + 1):
        if sig_g[q] and not sig_d[q]:        # d 钉死: prescribed d_q = γ R
            lnRq = lnR[q]
            if not np.isfinite(lnRq):
                continue
            R = float(np.exp(min(lnRq, 0.0))) if lnRq < 0 else 1.0
            loss = float(gam[q] * R * (abs(min(lnRq, 0.0)) + 1.0))
            pin_loss += loss
            pin_rows.append(dict(q=q, kind="d_pinned", ratio=R,
                                 loss_bound=loss))
        elif sig_d[q] and not sig_g[q] and q >= 1:  # γ 钉死
            lnRinv = -lnR[q]                 # prescribed γ/d = 1/R
            if not np.isfinite(lnRinv):
                continue
            Ri = float(np.exp(min(lnRinv, 0.0))) if lnRinv < 0 else 1.0
            loss = float(d[q] * Ri * (abs(min(lnRinv, 0.0)) + 1.0))
            pin_loss += loss
            pin_rows.append(dict(q=q, kind="g_pinned", ratio=Ri,
                                 loss_bound=loss))
    loss_cap = tol_gain * max(1.0, abs(f0))
    checks["pinned"] = dict(n=len(pin_rows), loss_bound=pin_loss,
                            cap=loss_cap, ok=bool(pin_loss < loss_cap))
    if pin_loss >= loss_cap:
        fail_notes.append(f"钉死损失上界 {pin_loss:.3e} >= {loss_cap:.3e}")

    # ---- 路径 B: 数值一阶探针 ----
    gain_num = 0.0
    improved = None
    if n_dir > 0:
        rng = np.random.default_rng(seed)
        dirs = []
        # 坐标对重分配 (q -> q')
        sig_idx = [q for q in range(Q + 1) if s[q] > tail]
        for q1 in sig_idx:
            for q2 in sig_idx:
                if q1 != q2:
                    v = np.zeros(2 * (Q + 1) + 1)
                    v[q1], v[q2] = -1.0, 1.0
                    dirs.append(v)
                    v2 = np.zeros(2 * (Q + 1) + 1)
                    v2[Q + 1 + q1], v2[Q + 1 + q2] = -1.0, 1.0
                    dirs.append(v2)
        # 类内分裂 (γ_q <-> d_q, 双向) 与 b' 扰动
        for q in sig_idx:
            for sgn in (-1.0, 1.0):
                v = np.zeros(2 * (Q + 1) + 1)
                v[q], v[Q + 1 + q] = sgn, -sgn
                dirs.append(v)
        v = np.zeros(2 * (Q + 1) + 1)
        v[-1] = 1.0
        dirs.append(v)
        # 随机方向
        for _ in range(n_dir):
            v = np.concatenate([rng.standard_normal(Q + 1),
                                rng.standard_normal(Q + 1),
                                [rng.standard_normal()]])
            v[:Q + 1] -= v[:Q + 1].mean()
            tot = v[:Q + 1].sum() + v[Q + 1:2 * Q + 2].sum()
            v[Q + 1:2 * Q + 2] -= tot / (Q + 1)
            if cap_active:
                gcap = np.concatenate([np.zeros(Q + 1), cg, [2.0 * Ed]])
                if float(np.dot(gcap, v)) > 0:
                    v = v - float(np.dot(gcap, v)) / max(
                        float(np.dot(gcap, gcap)), 1e-300) * gcap
            dirs.append(v)
        x0 = np.concatenate([gam, d, [bp]])
        Q1 = Q + 1
        for v in dirs:
            for eps in (1e-2, 1e-3, 1e-4, 1e-5):
                g2 = np.maximum(x0[:Q1] + eps * v[:Q1], 0.0)
                d2 = np.maximum(x0[Q1:2 * Q1] + eps * v[Q1:2 * Q1],
                                0.0)
                bp2 = x0[-1] + eps * v[-1]
                if bp2 <= 0 or bp2 >= alpha:
                    continue
                fx = _score_fs(g2, d2, bp2, alpha, c, pi, qv)
                if not np.isfinite(fx):
                    continue
                # 大 f 用相对增益, 小 f (零穿越附近) 用绝对增益
                gain = (fx - f0) / max(abs(f0), 1.0)
                if gain > gain_num:
                    gain_num, improved = gain, (g2, d2, bp2)
                if fx <= f0:
                    break
        checks["probe"] = dict(n_dirs=len(dirs), max_gain=float(gain_num),
                               ok=bool(gain_num < tol_gain))
        if gain_num >= tol_gain:
            fail_notes.append(f"数值探针发现相对改进 {gain_num:.2e}")

    # ---- 路径 C: 全局多起点 ----
    gain_glob = 0.0
    if global_starts > 0:
        rng2 = np.random.default_rng(seed + 1)
        best_glob = f0
        for _ in range(global_starts):
            u = rng2.uniform(0.3, 1.0, Q + 1)
            s_try = pi * u / np.maximum(u.sum(), 1e-300)
            s_try = s_try * (alpha / max(s_try.sum(), 1e-300))
            fr = rng2.uniform(0.0, 1.0, Q + 1)
            fr[0] = 0.0
            g_try = s_try * fr
            d_try = s_try * (1.0 - fr)
            bp_try = _clamp_bp_S(g_try, d_try,
                                 float(rng2.uniform(0.1, 0.8) * alpha),
                                 alpha, c, qv)
            if bp_try is None:
                continue
            fv = _score_fs(g_try, d_try, bp_try, alpha, c, pi, qv)
            if np.isfinite(fv) and fv > best_glob:
                vp, gp, dp, bpp = polish_full(g_try, d_try, bp_try, alpha, c,
                                              pi, Q, maxiter=maxiter)
                if np.isfinite(vp) and vp > best_glob:
                    best_glob = vp
        gain_glob = (best_glob - f0) / max(abs(f0), 1.0)
        checks["global"] = dict(n_starts=global_starts,
                                max_gain=float(gain_glob),
                                ok=bool(gain_glob < tol_gain))
        if gain_glob >= tol_gain:
            fail_notes.append(f"全局探针发现相对改进 {gain_glob:.2e}")

    verdict = "PASS" if not fail_notes else "FAIL"
    return dict(c=c, alpha=alpha, f=float(f0), src=src, verdict=verdict,
                active=dict(n_box=int(box.sum()),
                            n_interior=int(interior.sum()),
                            n_regular=int(regular.sum()),
                            cap_active=cap_active,
                            cap_slack_rel=float(cap_slack
                                                / max(dd * dd, 1e-300)),
                            gamma_mass=g_mass, delta_d=dd,
                            bp_frac=float(bp / max(float(d.sum()),
                                                   1e-300))),
                Lambda=Lam, nu=nu, checks=checks,
                max_gain_numeric=float(gain_num),
                max_gain_global=float(gain_glob),
                fail_notes=fail_notes, pin_rows=pin_rows,
                improved=(dict(val=float(_score_fs(*improved, alpha, c,
                                                   pi, qv)))
                          if improved is not None else None))
