"""R353: 诱导伪森林一阶矩的极限速率 R(alpha; d) 闭式（鞍点机器）与 DP/RS 三方互验.

结构（R346-R349 推导的延续）:
  ln N^PF_{k,e} ≈ ln k! − ln t! + t·ln T̃(w*) − k·ln w* + ln exp(Ũ(w*)),  t = k−e
  鞍点方程: w*[ t·T̃'/T̃ + Ũ' ] = k   (t>0 内点解; t=0 退化为边界 w*=w_c, 即 R_b)
  T̃(w) = w(1+P)^d − (d²w²/2)(1+P)^{2d−2},  P = wd(1+P)^{d−1}  (Newton 迭代)
  exp(Ũ(w)) = exp(−½ln(1−u) − u − u²/4),   u = w·d(d−1)·(1+P)^{d−2}
  w_c: P_c = 1/(d−2), u(w_c) = 1 (对数奇异).

R(α) = (1/n)[ ln C(n,k) + max_η (per-k·k) + 配对项 ],  k = αn, e = ηk
配对项: (dk−2e)ln(d(n−k)) + ln((2M−1)!!) − ln((dn−1)!!),  2M = dn(1−2α(1−η))
可行域: η ∈ [η_min, 1],  η_min = max(0, 1 − 1/(2α)).

验证: (i) R(α_b) = R_b（R349 闭式）; (ii) R(α) vs DP rate_k − α(1−d)ln n/n (k=600);
(iii) α₁(∞)（R=0 的根） vs 1−θ_RS(5) ≈ 0.6216 (popdyn 危机值).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from math import lgamma, log, sqrt, pi, exp
import numpy as np

from decycling.paths import out as result_path

EPS = 1e-9


def solve_P(w, d, p0=0.3):
    """P = w·d·(1+P)^{d-1} Newton 迭代 (w ≤ w_c)."""
    P = min(p0, 1.0 / (d - 2))
    for _ in range(300):
        f = P - w * d * (1 + P) ** (d - 1)
        fp = 1 - w * d * (d - 1) * (1 + P) ** (d - 2)
        step = f / fp
        Pn = P - step
        if Pn <= -1 or Pn >= 1 / (d - 2) * (1 + 1e-12):
            Pn = (P + min(P - step, 1 / (d - 2))) / 2
        P = Pn
        if abs(step) < 1e-15:
            break
    return P


def w_c(d):
    Pc = 1.0 / (d - 2)
    return Pc / (d * (1 + Pc) ** (d - 1))


def T_tilde(w, d):
    P = solve_P(w, d)
    return w * (1 + P) ** d - (d * d * w * w / 2) * (1 + P) ** (2 * d - 2)


def u_of_w(w, d):
    P = solve_P(w, d)
    return w * d * (d - 1) * (1 + P) ** (d - 2)


def expU(w, d):
    u = u_of_w(w, d)
    if u >= 1 - 1e-15:
        return -np.inf
    return -0.5 * log(1 - u) - u - u * u / 4


def lnN_saddle(k, e, d):
    """ln N^PF_{k,e} 鞍点渐近（含 O(ln k) 波动因子近似）."""
    t = k - e
    wc = w_c(d)
    if t <= 0:
        u1 = u_of_w(wc * (1 - 1e-9), d)
        sigma_c = (1 - u1) / 1e-9 * wc
        C0 = exp(-1.25) / sqrt(sigma_c)
        return lgamma(k + 1) + log(C0) - k * log(wc) - 0.5 * log(pi * k)
    # 内点鞍点: h(w) = w*(t*T'/T + U') - k = 0, h 递增; U' 数值
    def h(w):
        T = T_tilde(w, d)
        Td = (T_tilde(w + EPS, d) - T) / EPS
        Ud = (expU(w + EPS, d) - expU(w, d)) / EPS
        return w * (t * Td / T + Ud) - k
    lo, hi = wc * 1e-10, wc * (1 - 1e-9)
    if h(lo) > 0:
        # 鞍点退化到边界
        return lnN_saddle(k, k, d)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if h(mid) < 0:
            lo = mid
        else:
            hi = mid
    wstar = 0.5 * (lo + hi)
    T = T_tilde(wstar, d)
    return (lgamma(k + 1) - lgamma(t + 1) + t * log(T) - k * log(wstar)
            + expU(wstar, d))


def R_limit(alpha, d, n=2e5, n_eta=1500):
    """极限速率 (1/n)ln E[X_alpha]（鞍点闭式；ln n 项已消）."""
    k = alpha * n
    dn = d * n
    base = lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
    lden = lgamma(dn + 1) - (dn / 2) * log(2) - lgamma(dn / 2 + 1)
    eta_min = max(0.0, 1 - 1 / (2 * alpha)) if alpha > 0.5 else 0.0
    best = -np.inf
    for eta in np.linspace(eta_min, 1.0, n_eta):
        e = eta * k
        cross = d * k - 2 * e
        if cross < -1e-9 or cross > d * (n - k) + 1e-9:
            continue
        lc = lgamma(d * (n - k) + 1) - lgamma(d * (n - k) - cross + 1)
        rest = d * (n - k) - cross
        lp = lgamma(rest + 1) - (rest / 2) * log(2) - lgamma(rest / 2 + 1)
        lnN = lnN_saddle(int(round(k)), int(round(e)), d)
        if not np.isfinite(lnN):
            continue
        val = lnN + lc + lp - lden
        if val > best:
            best = val
    return (base + best) / n


def Rb_closed(d):
    ab = d / (2.0 * (d - 1.0))
    lwc = (d - 2) * log(d - 2) - log(d) - (d - 1) * log(d - 1)
    return (-(1 - ab) * log(1 - ab) - ab - ab * lwc
            + ab * (d - 2) * (log(ab) + log(d - 2) - 1) - (d / 2) * log(d) + d / 2)


if __name__ == "__main__":
    d = 5
    ab = d / (2.0 * (d - 1.0))
    print(f"d={d} alpha_b={ab:.6f} R_b(closed)={Rb_closed(d):.6f}")
    r = R_limit(ab, d)
    print(f"R_limit(alpha_b) = {r:.6f}  (应=R_b, 差={r - Rb_closed(d):+.2e})")
    for a in (0.60, 0.61, 0.615, 0.618, 0.620, 0.6216, 0.624):
        print(f"  R_limit({a}) = {R_limit(a, d):+.6f}")
