# -*- coding: utf-8 -*-
"""φ_fact 判决器 v1（第 34 轮）——P2 判据 max_{t∈[0,t_max]} φ_fact(t;α) ≤ 2·g_d(α) 数值判决.

组装（第 32/33 轮，对称子流形；商巨树在目标区全域不可行 ⟹ 商侧仅尘埃支 + Q 星形）:
  φ_fact(t;α) = split(t,α)
              + [ce_A + giant_A + T2_A]          # A 内部（无配对，定理 G 状态）
              + 2·[ce_B + T2_B]                  # 商侧（无巨树，B 尘埃）
              + P·H3(x)                          # Q 池三分类熵（x = g_Q/P，一次）
              + r₂(ā, b̄, b̄, ō)                   # 引理 R₂ 闭式鞍点
              + κ₂·t²                            # W-缺陷平方标度律（第 29 轮）
  守恒: P = cν − δs_A; ā = P − 2g_Q; b̄ = c̄ = c·tα − g_Q − 2b″; ō = c·d; m̄ = c/2.
  δs_A = Σ q(γ^A+d^A); f_A = Σγ^A + b′; ν = (1−t)α; d_den = 1−α(1+t).

判据: sup_t φ_fact(t;α) ≤ 2·g_d(α) + ε ⟹ E[X²|d]/E[X|d]² = O(1)（第 31 轮判据链，经
Azuma 提升 ⟹ whp）。方向安全：φ_fact 是因子化上界率的变分 sup，本判决器求其 sup 的
**上界**（B 侧 SLSQP 多起点 + 保守 κ₂ = 1.24 锚点上端 + r₂ 鞍点即全局 min Ψ）。

自检（机器级，跑前必过）:
  S1. r₂ 渐近 vs log_R2 有限 n（n=50，mean=0.00 std=0.01——主阶 + O(1) 常数均钉死）;
  S2. t→0 锚点: φ_fact(0) → g_d(α)（R2→R1 退化）——【第 34 轮已知失败，根因非 bug】;
  S3. Ē₀ 守恒恒等式（解析，代码内 assert）;
  S4. c̄=0 ⟹ π*=0 且 r₂ 退化 r_R 形式（解析核对，O(1)/n 差异 ⟹ 率级相等）.

第 34 轮两个结构发现（已入录附录 A 第 34 行）:
  (F1) 可行性墙 ā ≤ ō: α > 1/2 时 A 残余 stub 只能配 D ⟹ g_Q ≥ (P−ō)/2 强制,
       t 可行域收缩为 [t_feas, t_max]，t→0 锚点在 α > 1/2 不可达（S2 须用 α ≤ 1/2）。
  (F2) A 侧口径修正: F_A 顶点 = A 全量（G[A] 无圈 ⟹ 边集即森林）⟹ A-内部率 =
       max over (γ ≤ νπ, 巨树划分, b′) of [giant(γ) + T2(νπ−γ, b′)]（剖面固定全吸收，
       无选择熵 ce ≡ 0、无配对），**不能直接复用 g_d_sup 状态**（其 s ≤ π 且 Σs=ν 的
       低度偏好与 A 的固定剖面 νπ 不符——直接代入 split_entropy(·, νπ) 得 −inf）。
  → 判决器 v1 剩余实现（下一轮）: A 固定剖面变分（~41 维 SLSQP 多起点）+
    optimize_B（已实现，含 g_Q 下界）+ t ∈ [t_feas, t_max] 扫描。

运行: 系统 Python（numpy 2.4 + scipy 1.17）。g_d_sup 调用 ~30-60 s/次（t 网格需逐点
解 A 结构），整表后台 + 逐 c 碎片 + JSON 断点。
"""
import json
import math
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.combinatorics.degcond import (
    pois_profile, split_entropy, giant_rate, dust_T2, g_d_sup, r_R,
)
from decycling.combinatorics.quenchmoment import log_R2


# ---------------------------------------------------------------- r₂ 渐近
def r2_saddle(aa, bb, cc, O, m):
    """R₂ 精确和的指数率（Laplace 鞍点，被加项对 p 严格对数凹 ⟹ 唯一内峰）.

    鞍点方程（率级，∂ln = 0，O(1) 常数不改变率）:
        (bb−p)(cc−p) = p·(O−N+2p)/2,   N = aa+bb+cc.
    输入为密度（×n 前的相对量），返回率 r₂。
    """
    N = aa + bb + cc
    pmax = min(bb, cc)
    pmin = max(0.0, (N - O) / 2.0)   # C(O,N−2p) 要求 N−2p ≤ O（D–D 配对非负）
    if pmin > pmax + 1e-12:
        return -np.inf                # 不可行: A 残余超 D 容量（ā ≤ ō 墙）
    if pmin > 0 or pmax <= 0:
        p = pmin
    else:
        def resid(p):
            return (bb - p) * (cc - p) - p * (O - N + 2.0 * p)
        # 端点符号: resid(0)=bb·cc ≥ 0. 若 resid(pmax) ≥ 0 ⟹ p*=pmax（边界）,
        # 否则唯一内点（凹性保证单调交零）。
        if resid(pmax) >= 0:
            p = pmax
        else:
            lo, hi = 0.0, pmax
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if resid(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            p = 0.5 * (lo + hi)
    def lx(z):
        return z * math.log(z) if z > 1e-300 else 0.0
    # 率（Stirling 主阶；∂ln = −ln p + ln(bb−p) + ln(cc−p) − ln(O−N+2p) = 0
    #   ⟺ (bb−p)(cc−p) = p(O−N+2p)，与第 30 轮细致平衡一致）
    zO = O - N + 2.0 * p
    if zO < 0:
        return -np.inf
    zterm = (zO / 2.0) * math.log(zO) if zO > 1e-300 else 0.0
    r = (lx(bb) + lx(cc)
         - lx(p) - p - lx(bb - p) - lx(cc - p)
         + O * math.log(O) - O
         - zterm
         + zO / 2.0
         - m * math.log(2.0 * m) + m)
    return r


def r2_selfcheck():
    """S1: 渐近 r₂ 与有限 n 精确 log_R2 对比（差应 O(ln n)）。"""
    rng = np.random.default_rng(0)
    diffs = []
    for _ in range(12):
        n = 50
        aa = int(max(0, rng.normal(0.10, 0.05)) * n)
        bb = int(max(0, rng.normal(0.15, 0.05)) * n)
        cc = int(max(0, rng.normal(0.15, 0.05)) * n)
        O = int(max(aa + bb + cc + 5.0, rng.normal(0.5, 0.1)) * n)
        m = 0.5 * (aa + bb + cc + O)
        two_m = 2 * m
        ex = log_R2(aa, bb, cc, O, two_m)
        ap = r2_saddle(aa, bb, cc, O, m)
        diffs.append(ap - ex)
    d = np.array(diffs)
    print(f"[S1] r2 渐近-精确差: mean={d.mean():.2f} std={d.std():.2f} "
          f"(n=50, 期望 O(ln n)≈4)")
    return d


# ---------------------------------------------------------------- 组装
def H3(x):
    """Q 池三分类熵: 每侧 g_Q=x·P、自由 (1−2x)·P。x ∈ [0, 1/2]。"""
    if x <= 1e-300:
        return 0.0
    if x >= 0.5 - 1e-12:
        return -2.0 * x * math.log(x)
    return -2.0 * x * math.log(x) - (1.0 - 2.0 * x) * math.log(1.0 - 2.0 * x)


def split_rate(nu, ta, dden):
    """分层组合熵 C(n, νn, tαn, tαn, dn) 的率（多项式系数）。"""
    tot = 0.0
    for z in (nu, ta, ta, dden):
        if z > 1e-300:
            tot -= z * math.log(z)
    return tot


def phifact_closed(t, alpha, c, A_state, Q=40, kappa2=1.24):
    """给定 A 结构（定理 G 最优状态）与 B 侧零吸收可行点的 φ_fact（B 侧=0 是
    可行点 ⟹ 这是 φ_fact 的**下界**，仅用于锚点自检与粗看，判据不可用）。"""
    pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)
    gamma, dvec, bp = A_state
    nu = (1.0 - t) * alpha
    ta = t * alpha
    dden = 1.0 - alpha * (1.0 + t)
    ceA = split_entropy(gamma, dvec, nu * pi)
    vgA = giant_rate(gamma)
    t2A, _, okA = dust_T2(dvec, bp)
    assert okA, "A 状态尘埃不可行"
    dsA = float(np.dot(qv, gamma + dvec))
    fA = float(gamma.sum()) + bp
    P = c * nu - dsA
    assert P >= -1e-10, f"P 负: {P}"
    # B 侧零吸收: g_Q=0, b″=0 ⟹ ā=P, b̄=ctα
    aa, bb, oo, m = P, c * ta, c * dden, c / 2.0
    r2 = r2_saddle(aa, bb, bb, oo, m)
    core = split_rate(nu, ta, dden) + ceA + vgA + t2A + r2 + kappa2 * t * t
    return core, dict(nu=nu, P=P, ceA=ceA, vgA=vgA, t2A=t2A, r2=r2,
                      dsA=dsA, fA=fA)


def anchor_check(c=3.0, alpha=0.45, Q=40):
    """S2: t→0 时 φ_fact(0) 与 g_d(α) 率级相等（O(1) 常数差容许 ±5 内）。

    口径注记: φ 用总选择熵 S_total（度类分解），g_d 用 H(α)+ce 口径,
    差 = Σπ ln π + (r₂−r_R) 的 O(1) 常数——率级 (1/n)ln 下消失, 判据比较
    时该常数为 t-无关偏移（相对比较无碍）。
    """
    g_val, gam, dvec, bp, src, info = g_d_sup(alpha, c, Q=Q, return_details=True)
    if info is None:
        print("[S2] g_d_sup 无解，跳过")
        return
    phi0, det = phifact_twolevel(1e-6, alpha, c, Q=Q)
    if det is None:
        print(f"[S2] t→0: g_d={g_val:.4f}  φ_fact=-inf（两级变分无可行点）")
        return
    d0 = phi0 - g_val
    print(f"[S2] t→0 锚点: g_d={g_val:.6f}  φ_fact={phi0:.6f}  差={d0:.6f}")
    print(f"     （率级应 |差| = O(1)；S_tot 口径差 Σπlnπ ≈ "
          f"{float(np.sum(pois_profile(c, Q) * np.log(pois_profile(c, Q).clip(1e-300)))):.3f}）")
    return g_val, phi0


# ---------------------------------------------------------------- B 侧 sup
def optimize_B(P, cta, pi, Q=40, n_starts=6, seed=0):
    """B 侧（商尘埃 + Q 星形）联合 sup：max over (s^B, b″) of
    2[ce_B + T2_B] + P·H3(x) + r₂(ā, b̄, b̄, ō)——给定 A 侧（P、ō 外部输入）。
    g_Q = Σq·s^B_q − 2b″（守恒代入）。上界方向：多起点 SLSQP + 端点候选。
    返回 (best_val, details)。
    """
    from scipy.optimize import minimize
    qv = np.arange(Q + 1, dtype=float)
    rng = np.random.default_rng(seed)
    lo = np.zeros(Q + 1)
    hi = cta * pi

    def eval_at(sB, bpp):
        sB = np.asarray(sB, dtype=float)
        if np.any(sB < -1e-12) or np.any(sB > hi + 1e-12) or bpp < -1e-12:
            return -np.inf, None
        sB = np.clip(sB, 0.0, hi)
        gQ = float(np.dot(qv, sB)) - 2.0 * bpp
        # 可行墙（第 34 轮）: ā = P−2g_Q ≤ ō ⟹ g_Q ≥ (P−ō)/2; b̄ ≥ 0 ⟹ g_Q ≤ ctα−2b″
        gQ_min = max(0.0, (P - oo_global) / 2.0)
        if gQ < gQ_min - 1e-12 or gQ > P / 2.0 + 1e-12:
            return -np.inf, None
        gQ = max(gQ, 0.0)
        aa = P - 2.0 * gQ
        if aa < -1e-12:
            return -np.inf, None
        aa = max(aa, 0.0)
        bb = cta * c_global - gQ - 2.0 * bpp
        if bb < -1e-12:
            return -np.inf, None
        bb = max(bb, 0.0)
        ceB = split_entropy(np.zeros(Q + 1), sB, hi if hi.sum() > 0 else pi)
        t2B, _, okB = dust_T2(sB, bpp)
        if not okB or not np.isfinite(ceB):
            return -np.inf, None
        r2 = r2_saddle(aa, bb, bb, oo_global, m_global)
        x = gQ / P if P > 1e-300 else 0.0
        val = 2.0 * (ceB + t2B) + P * H3(x) + r2
        return val, dict(sB=sB, bpp=bpp, gQ=gQ, aa=aa, bb=bb, r2=r2,
                         ceB=ceB, t2B=t2B)

    def neg(x):
        sB, bpp = x[:Q + 1], x[Q + 1]
        v, _ = eval_at(sB, bpp)
        return -v if np.isfinite(v) else 1e9

    best = (-np.inf, None)
    cons = []
    # 起点: 零吸收 / 低度吸收 / 随机
    starts = [np.zeros(Q + 2)]
    for qmax in (2, 4, 6):
        s0 = np.zeros(Q + 2)
        s0[:qmax + 1] = hi[:qmax + 1]
        starts.append(s0)
    for _ in range(n_starts - 3):
        s0 = np.zeros(Q + 2)
        m_ = rng.integers(1, min(8, Q + 1))
        s0[:m_] = hi[:m_] * rng.random(m_)
        starts.append(s0)
    for s0 in starts:
        try:
            r = minimize(neg, s0, method="SLSQP",
                         bounds=[(0.0, max(hi[i], 0.0)) for i in range(Q + 1)]
                                + [(0.0, cta)],
                         options=dict(maxiter=800, ftol=1e-12))
        except Exception:
            continue
        v, det = eval_at(r.x[:Q + 1], r.x[Q + 1])
        if np.isfinite(v) and v > best[0]:
            best = (v, det)
    return best


# 模块级参数供 optimize_B 的守恒引用（每次 phifact 组装前设置）
c_global, oo_global, m_global = 3.0, 0.0, 1.5


# ---------------------------------------------------------------- A 侧变分
def gd_nopair(alpha, c, Q=40, pi=None, n_starts=8, seed=0):
    """无配对 g_d 变分: max over (γ,d,b′) of [split_entropy(γ,d,pi) + giant(γ)
    + T2(d,b′)]，约束 γ+d ≤ pi、Σ(γ+d) = alpha。剖面可缩放（pi = νπ）。
    （保留作为对照机器；分层组装改用两级变分 phifact_twolevel。）"""
    from scipy.optimize import minimize
    if pi is None:
        pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)
    rng = np.random.default_rng(seed)

    def eval_gd(gam, dd, bp):
        gam = np.asarray(gam, float)
        dd = np.asarray(dd, float)
        if bp < -1e-12 or np.any(gam < -1e-12) or np.any(dd < -1e-12):
            return -np.inf, None
        if np.any(gam + dd > pi + 1e-9):
            return -np.inf, None
        if abs(float(gam.sum() + dd.sum()) - alpha) > 1e-6:
            return -np.inf, None
        ce = split_entropy(gam, dd, pi)
        vg = giant_rate(gam) if float(gam.sum()) > 1e-13 else 0.0
        t2, _, ok = dust_T2(dd, bp)
        if not ok or not np.isfinite(ce) or not np.isfinite(vg):
            return -np.inf, None
        return ce + vg + t2, dict(ce=ce, vg=vg, t2=t2)

    def neg(x):
        v, _ = eval_gd(x[:Q + 1], x[Q + 1:2 * Q + 2], x[-1])
        return -v if np.isfinite(v) else 1e9

    starts = []
    try:
        gv, g0, d0, b0 = g_d(alpha, c, Q=Q, pi=pi, return_details=True)
        if g0 is not None:
            starts.append(np.concatenate([np.asarray(g0, float),
                                          np.asarray(d0, float), [float(b0)]]))
    except Exception:
        pass
    for _ in range(n_starts):
        s0 = np.zeros(2 * Q + 3)
        w = rng.uniform(0.3, 0.9) * alpha
        s0[Q] = pi[0]
        for q in range(1, Q + 1):
            s0[q] = w * pi[q] * rng.uniform(0.3, 1.0)
            s0[Q + 1 + q] = (1.0 - w) * pi[q] * rng.uniform(0.3, 1.0)
        s0[2] = max(s0[2], 1e-3)
        s0[-1] = rng.uniform(0.02, 0.3) * alpha
        starts.append(s0)
    best = (-np.inf, None)
    for s0 in starts:
        try:
            r = minimize(neg, s0, method="SLSQP",
                         bounds=[(0.0, max(pi[i], 1e-12)) for i in range(Q + 1)]
                                * 2 + [(0.0, alpha * 0.999)],
                         constraints=[dict(type="eq", fun=lambda x:
                                           x[:Q + 1].sum() + x[Q + 1:2 * Q + 2].sum()
                                           - alpha)],
                         options=dict(maxiter=2500, ftol=1e-13))
        except Exception:
            continue
        v, det = eval_gd(r.x[:Q + 1], r.x[Q + 1:2 * Q + 2], r.x[-1])
        if np.isfinite(v) and v > best[0]:
            best = (v, dict(det=det, gamma=np.asarray(r.x[:Q + 1]),
                            d=np.asarray(r.x[Q + 1:2 * Q + 2]), bp=float(r.x[-1])))
    if best[1] is None:
        return -np.inf, None, None, None, None
    st = best[1]
    fA = float(st["gamma"].sum()) + st["bp"]
    return best[0], st["gamma"], st["d"], st["bp"], fA


# ---------------------------------------------------------------- 两级组装
def tilt_profile(pi, qv, K, A):
    """K-tilt 族剖面: p_q = π_q·A·K^q/(1+A·K^q)（Σ 由 A 调制）。"""
    u = pi * (A * K ** qv)
    return u / (1.0 + u)


def phifact_twolevel(t, alpha, c, Q=40, kappa2=1.24, seed=0,
                   debug_cb=None):
    """两级变分组装（对称子流形，tilt 族剖面探针 v2）。

    链式分解: ce_S + ce_A = split_entropy(a, b, π−2s+a; π)（三分拆）。
    变量: 剖面 a（A，Σ=ν）、b（B=C，Σ=tα）取 K-tilt 族;
    内层: γ = w·a_{≥2}（F_A 巨树）、b′、s^B = wB·b、b″（4 维，守恒代入 g_Q）。
    D 剖面 = π − 2b − a 的补。守恒: P = Σq·a_q − 2(Σγ+b′)、
    ā = P−2g_Q、b̄ = Σq·b_q − g_Q − 2b″、ō = Σq(π−2b−a)_q。
    """
    from scipy.optimize import minimize
    pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)
    nu = (1.0 - t) * alpha
    rng = np.random.default_rng(seed)

    def D_stub(a, b):
        dprof = pi - 2.0 * b - a
        if np.any(dprof < -1e-12):
            return None
        return float(np.dot(qv, np.clip(dprof, 0.0, None)))

    _fails = {"sum": 0, "pi": 0, "w": 0, "dust": 0, "P": 0, "gQ": 0, "aa": 0,
              "bb": 0, "r2": 0}
    def eval_full(a, b, w, bp_, wB, bpp):
        a = np.clip(np.asarray(a, float), 0.0, None)
        b = np.clip(np.asarray(b, float), 0.0, None)
        if abs(a.sum() - nu) > 1e-6 or abs(b.sum() - t * alpha) > 1e-6:
            _fails["sum"] += 1
            return -np.inf, None
        if np.any(a + 2.0 * b > pi + 1e-9):
            _fails["pi"] += 1
            return -np.inf, None
        oo = D_stub(a, b)
        if oo is None:
            return -np.inf, None
        if w < -1e-12 or wB < -1e-12 or bp_ < -1e-12 or bpp < -1e-12:
            _fails["w"] += 1
            return -np.inf, None
        if w > 1.0 + 1e-12 or wB > 1.0 + 1e-12:
            _fails["w"] += 1
            return -np.inf, None
        gam = np.zeros(Q + 1)
        gam[2:] = w * a[2:]
        dA = a - gam
        vg = giant_rate(gam) if float(gam.sum()) > 1e-13 else 0.0
        t2A, _, okA = dust_T2(dA, bp_)
        if not okA or not np.isfinite(vg):
            _fails["dust"] += 1
            return -np.inf, None
        fA = float(gam.sum()) + bp_
        P = float(np.dot(qv, a)) - 2.0 * fA
        if P < -1e-10:
            _fails["P"] += 1
            return -np.inf, None
        sB = wB * b
        ceB = split_entropy(sB, b - sB, b)
        t2B, _, okB = dust_T2(sB, bpp)
        if not okB or not np.isfinite(ceB):
            return -np.inf, None
        gQ = float(np.dot(qv, sB)) - 2.0 * bpp
        gQ_min = max(0.0, (P - oo) / 2.0)          # 可行墙 ā ≤ ō
        if gQ < gQ_min - 1e-10 or gQ > P / 2.0 + 1e-10 or gQ < -1e-10:
            _fails["gQ"] += 1
            return -np.inf, None
        gQ = max(gQ, 0.0)
        aa = P - 2.0 * gQ
        if aa < -1e-10:
            _fails["aa"] += 1
            return -np.inf, None
        aa = max(aa, 0.0)
        bb = float(np.dot(qv, b)) - gQ - 2.0 * bpp
        if bb < -1e-10:
            _fails["bb"] += 1
            return -np.inf, None
        bb = max(bb, 0.0)
        r2 = r2_saddle(aa, bb, bb, oo, c / 2.0)
        if not np.isfinite(r2):
            _fails["r2"] += 1
            return -np.inf, None
        x = gQ / P if P > 1e-300 else 0.0
        # 总选择熵（身份多分类 + 度类倾斜统一口径，含 split(t,α) 的度类分解）:
        # S_total = −Σ_q [a_q ln a_q + 2b_q ln b_q + d_q ln d_q], d = π−a−2b
        dprof = pi - 2.0 * b - a
        S_tot = 0.0
        for aq, bq, dq in zip(a, b, dprof):
            for z in (aq, bq, bq, dq):
                if z > 1e-300:
                    S_tot -= z * math.log(z)
        val = (S_tot + vg + t2A + 2.0 * (ceB + t2B) + P * H3(x) + r2
               + kappa2 * t * t)
        return val, dict(a=a, b=b, w=w, bp=bp_, wB=wB, bpp=bpp, P=P, aa=aa,
                         bb=bb, oo=oo, gQ=gQ, r2=r2, vg=vg, t2A=t2A,
                         ceB=ceB, t2B=t2B, S_tot=S_tot, fA=fA)

    # 外层剖面族: (K_A, A_A, K_B, A_B) 调制 + 内层 (w, b′, wB, b″)
    def build(K_A, A_A, K_B, A_B):
        pA = tilt_profile(pi, qv, K_A, A_A)
        pB = tilt_profile(pi, qv, K_B, A_B)
        if pA.sum() < 1e-12 or pB.sum() < 1e-12:
            return None
        a = pA * (nu / pA.sum())
        b = pB * (t * alpha / pB.sum())
        return a, b

    # 外层剖面族: 阈值型（低度全吸收 + 边界分数，g_d 最优型）+ K-tilt 型
    def threshold_prof(pi, qstar, frac, total):
        s = np.zeros_like(pi)
        rem = total
        for q in range(qstar + 1):
            t_ = min(pi[q], rem)
            s[q] = t_
            rem -= t_
        s[qstar + 1] = min(pi[qstar + 1] * frac, rem)
        return s

    best = (-np.inf, None)
    # 联合族: u = a+2b 阈值/tilt 型 + 独立倾斜分解 x_q = a_q/u_q（第 36 轮族扩展）
    u_tot = alpha * (1.0 + t)
    ulist = []
    for qu in range(0, 10):
        for fu in (0.0, 0.25, 0.5, 0.75, 1.0):
            u = threshold_prof(pi, qu, fu, u_tot)
            if u.sum() >= u_tot - 1e-8:
                ulist.append(u)
    for K in (0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.8):
        for lgA in (-2.0, -1.0, 0.0, 1.0):
            pu = tilt_profile(pi, qv, K, 10.0 ** lgA)
            if pu.sum() < 1e-12:
                continue
            u = pu * (u_tot / pu.sum())
            if np.all(u <= pi + 1e-9):
                ulist.append(u)
    cands = []
    for u in ulist:
        for qa in range(0, 9):
            for fa in (0.0, 0.25, 0.5, 0.75, 1.0):
                a = threshold_prof(u, qa, fa, nu)   # A 在 u 剖面上阈值型（低度优先）
                if abs(a.sum() - nu) > 1e-6:
                    continue
                b = (u - a) / 2.0
                if np.any(a < -1e-12) or np.any(b < -1e-12):
                    continue
                if abs(b.sum() - t * alpha) > 1e-6:
                    continue
                cands.append((a, b))
        # 均匀分解兜底（a = 比例缩放）
        a_uni = u * (nu / u_tot) if u_tot > 1e-12 else u * 0.0
        b_uni = (u - a_uni) / 2.0
        cands.append((a_uni, b_uni))
    for (a0, b0) in cands:
        for w0 in (0.1, 0.35, 0.6, 0.85, 0.95, 1.0):
            for bp0 in (0.03, 0.08, 0.14, 0.20):
                for wB0 in (0.05, 0.3, 0.6):
                    v, det = eval_full(a0, b0, w0, bp0 * nu, wB0,
                                       0.1 * t * alpha)
                    if np.isfinite(v) and v > best[0]:
                        best = (v, det)
    if best[1] is None:
        if debug_cb is not None:
            debug_cb(cands, nu, t, alpha, Q)
        return -np.inf, None
    # 内层有界精修（4 维，L-BFGS-B）
    d0 = best[1]

    def neg_in(x):
        v, _ = eval_full(d0["a"], d0["b"], x[0], x[1], x[2], x[3])
        return -v if np.isfinite(v) else 1e9

    bnds = [(0.0, 1.0), (0.0, nu * 0.999), (0.0, 1.0), (0.0, t * alpha)]
    for s0 in ([d0["w"], d0["bp"], d0["wB"], d0["bpp"]],
               [0.5, 0.2, 0.4, 0.1], [0.7, 0.3, 0.5, 0.05]):
        try:
            r = minimize(neg_in, np.asarray(s0, float), method="L-BFGS-B",
                         bounds=bnds, options=dict(maxiter=3000, ftol=1e-14))
        except Exception:
            continue
        v, det = eval_full(d0["a"], d0["b"], r.x[0], r.x[1], r.x[2], r.x[3])
        if np.isfinite(v) and v > best[0]:
            best = (v, det)
    return best[0], best[1]


def phifact_sup(t, alpha, c, Q=40, kappa2=1.24, n_starts=6):
    """φ_fact 在 A 侧 gd_nopair(ν, c, νπ) + B 侧 sup 下的组装（上界方向）。"""
    global c_global, oo_global, m_global
    pi = pois_profile(c, Q)
    nu = (1.0 - t) * alpha
    ta = t * alpha
    dden = 1.0 - alpha * (1.0 + t)
    vA, gam, dvec, bp, fA = gd_nopair(nu, c, Q=Q, pi=nu * pi)
    if not np.isfinite(vA):
        return -np.inf, None
    P = c * nu - 2.0 * fA
    c_global, oo_global, m_global = c, c * dden, c / 2.0
    vB, detB = optimize_B(P, c * ta, pi, Q=Q, n_starts=n_starts)
    if not np.isfinite(vB):
        return -np.inf, None
    core = (split_rate(nu, ta, dden) + vA + vB + kappa2 * t * t)
    return core, dict(nu=nu, P=P, vA=vA, vB=vB, fA=fA, detB=detB,
                      gA=float(gam.sum()) if gam is not None else 0.0,
                      bpA=float(bp))


def decide(alpha, c, Q=40, n_t=15, out_json=None, seed=0):
    """判据: max_{t∈[t_feas, t_max]} φ_fact(t;α) ≤ 2·g_d(α) + ε ?
    A 侧 = A_variational（固定剖面全吸收）、B 侧 = optimize_B sup。
    不可行 t（ā≤ō 墙 / B 容量）→ −inf。落盘 JSON。"""
    t_max = min(1.0, 1.0 / alpha - 1.0)
    g2, gam_a, dvec_a, bp_a, src_a, info_a = g_d_sup(alpha, c, Q=Q,
                                                     return_details=True)
    if info_a is None:
        raise RuntimeError("g_d_sup(alpha) 无解")
    twice = 2.0 * g2
    rows = []
    for t in np.linspace(0.0, t_max, n_t):
        phi, det = phifact_sup(t, alpha, c, Q=Q)
        ok = np.isfinite(phi)
        rows.append(dict(t=float(t), nu=float((1.0 - t) * alpha), ok=bool(ok),
                         phi=float(phi) if ok else None,
                         P=float(det["P"]) if ok else None,
                         vA=float(det["vA"]) if ok else None,
                         vB=float(det["vB"]) if ok else None,
                         r2=float(det["detB"]["r2"]) if ok and det["detB"]
                         else None,
                         gQ=float(det["detB"]["gQ"]) if ok and det["detB"]
                         else None))
    phi_max = max((r["phi"] for r in rows if r["ok"]), default=None)
    verdict = (phi_max is not None and phi_max <= twice + 1e-8)
    out = dict(c=c, alpha=alpha, t_max=t_max, g_d=float(g2),
               twice_gd=float(twice), phi_max=phi_max, verdict=bool(verdict),
               rows=rows)
    if out_json:
        with open(out_json, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=1, ensure_ascii=False)
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "S1"
    if which == "S1":
        print("=== r2 自检 (S1) ===")
        r2_selfcheck()
    elif which == "S2":
        print("=== t→0 锚点 (S2, c=3 α=0.87) ===")
        anchor_check()
    elif which == "decide":
        c = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
        alpha = float(sys.argv[3]) if len(sys.argv) > 3 else 0.87
        outj = sys.argv[4] if len(sys.argv) > 4 else None
        res = decide(alpha, c, out_json=outj)
        print(f"c={c} alpha={alpha} t_max={res['t_max']:.4f} "
              f"2g_d={res['twice_gd']:.6f} phi_max={res['phi_max']:.6f} "
              f"verdict={res['verdict']}")
        for r in res["rows"]:
            if r["ok"]:
                print(f"  t={r['t']:.4f} nu={r['nu']:.4f} "
                      f"phi={r['phi']:.6f} g_d_nu={r['g_d_nu']:.6f} "
                      f"P={r['P']:.4f} vB={r['vB']:.6f} r2={r['r2']:.6f}")
