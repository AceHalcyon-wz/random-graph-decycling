# -*- coding: utf-8 -*-
"""第十五轮 · R15-A: g_d 的 KKT 求解器定版与交叉验证.

## 背景
第 14 轮把 g_d 的 sup 交给结构化网格 + SLSQP (degcond.g_d). 第 14 轮补记
推导了 KKT 驻点结构; 第 15 轮开局写了两份候选实现:

  v1 = decycling.degcond.g_d_kkt   (未知量 (lnK, b', gamma, qbar), y 派生)
  v2 = 原 research/bounds/_kkt_new.py（草稿，已删） 的草稿  (未知量 (lnK0, y, b', gamma, qbar),
                                     y 显式 —— 避开 v1 在 y->1 附近的奇异;
                                     草稿定版为本脚本后已于 2026-09-02 整理删除)

本脚本把 v2 补成完整可导入模块, 与 v1 及网格 g_d 三方对照:

  * KKT 是**驻点**方程的解, 网格是**族内上确界**; 二者不一致时取 max
    (KKT 更高 => 网格漏解; 网格更高 => KKT 未收敛到全局或驻点是鞍点).
  * 三方一致 => sup 得到认证 (下一轮做 KKT 系统的存在唯一性).

用法: python research/bounds/gd_kkt_solver.py [--full]
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import degcond as DG   # noqa: E402


# ---------------------------------------------------------------------------
# v2: y-参数化的 KKT 求解器 (草稿补完)
# ---------------------------------------------------------------------------

def _solve_A(kv, wq, qv, pi, alpha):
    lo, hi = 1e-300, 1e300
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        s = float(np.sum(pi * mid * kv ** qv * wq / (1.0 + mid * kv ** qv * wq)))
        if s < alpha:
            lo = mid
        else:
            hi = mid
    A = np.sqrt(lo * hi)
    return A, kv ** qv * wq


def g_d_kkt2(alpha, c, Q=40, pi=None, return_details=False, warm=True):
    """g_d 的 KKT 解析求解器 v2 (y 显式参数化).

    变分: g_d = max_{gamma,d,b'} [split_entropy + giant + T2_dust + r_R],
    约束 sum(gamma+d) = alpha (乘子 ln A). 内部解驻点:

      s_q/rem_q = A K0^q w_q,   w_q = eMg(q) + y^q,   rem_q = pi_q - s_q,
      gamma_q/s_q = eMg(q)/w_q,  d_q/s_q = y^q/w_q,
      K0 = w/(c - delta_s),  y = delta_d/(delta_d - 2b'),
      b'-FOC (内部): 2b'/(y-1)^2 = w;  容量约束激活 (临界尘埃): 2b' E_d = dd^2,
      w = c - 2 delta_s + 2 b,  b = gamma + b'.
    """
    from scipy.optimize import least_squares
    if pi is None:
        pi = DG.pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)

    def build(lnK0, y, bprime, gam, qbar):
        K0 = np.exp(lnK0)
        if gam > 1e-12 and qbar > 2.0 + 1e-9:
            a1 = (qbar - 1.0) * gam
            a2 = (qbar - 2.0) * gam
            if a1 <= 0 or a2 <= 0:
                return None
            eMg = np.exp(np.log(np.maximum(qv, 1.0)) + (qv - 1.0) * np.log(a1)
                         - (qv - 2.0) * np.log(a2))
            eMg = np.where(qv >= 1.0, eMg, 0.0)
            wq = eMg + y ** qv
        else:
            eMg = np.zeros(Q + 1)
            wq = y ** qv
        A, base = _solve_A(K0, wq, qv, pi, alpha)
        s = pi * A * base / (1.0 + A * base)
        gamv = np.where(qv >= 1.0, s * eMg / wq, 0.0)
        d = s * y ** qv / wq
        return gamv, d, A

    def objective(gamv, d, bprime):
        g = float(np.sum(gamv))
        if abs(g + float(np.sum(d)) - alpha) > 1e-5:
            return -np.inf
        b_tot = g + bprime
        if b_tot >= alpha - 1e-10 or bprime <= 0:
            return -np.inf
        ce = DG.split_entropy(gamv, d, pi)
        if not np.isfinite(ce):
            return -np.inf
        vg = DG.giant_rate(gamv) if g > 1e-13 else 0.0
        if not np.isfinite(vg):
            return -np.inf
        t2, _, ok = DG.dust_T2(d, bprime)
        if not ok:
            return -np.inf
        rr = DG.r_R(float(np.dot(qv, gamv + d)), b_tot, c)
        if not np.isfinite(rr):
            return -np.inf
        return ce + vg + t2 + rr

    def _agg(gamv, d, bprime):
        G = float(np.sum(gamv))
        dd = float(np.dot(qv, d))
        Ed = float(np.dot(qv * (qv - 1.0), d))
        ds = float(np.dot(qv, gamv + d))
        b = G + bprime
        w_out = c - 2.0 * ds + 2.0 * b
        denom = dd - 2.0 * bprime
        if denom <= 1e-15 or w_out <= 1e-15 or ds >= c or bprime <= 0:
            return None
        return G, dd, Ed, ds, b, w_out, dd / denom

    def resids_mixed(x, cap):
        lnK0, y, bprime, gam, qbar = x
        built = build(lnK0, y, bprime, gam, qbar)
        if built is None:
            return [1e3] * 5
        gamv, d, _ = built
        ag = _agg(gamv, d, bprime)
        if ag is None:
            return [1e3] * 5
        G, dd, Ed, ds, b, w_out, y_impl = ag
        r1 = lnK0 - np.log(w_out / (c - ds))
        r2 = y - y_impl
        r3 = ((2.0 * bprime * Ed - dd * dd) if cap else
              (np.log(2.0 * bprime / (y_impl - 1.0) ** 2) - np.log(w_out)))
        r4 = G - gam
        r5 = (float(np.dot(qv, gamv)) / G - qbar) if G > 1e-12 else (2.0 - qbar)
        return [r1, r2, r3, r4, r5]

    def resids_dust(x, cap):
        lnK0, y, bprime = x
        built = build(lnK0, y, bprime, 0.0, 2.5)
        if built is None:
            return [1e3] * 3
        gamv, d, _ = built
        ag = _agg(gamv, d, bprime)
        if ag is None:
            return [1e3] * 3
        G, dd, Ed, ds, b, w_out, y_impl = ag
        return [lnK0 - np.log(w_out / (c - ds)), y - y_impl,
                ((2.0 * bprime * Ed - dd * dd) if cap else
                 (np.log(2.0 * bprime / (y_impl - 1.0) ** 2) - np.log(w_out)))]

    starts_mixed = []
    if warm:
        try:
            _, gam0, d0, bp0 = DG.g_d(alpha, c, Q=Q, return_details=True)
            if gam0 is not None and float(np.sum(gam0)) > 1e-6:
                g0 = float(np.sum(gam0))
                qb0 = float(np.dot(qv, gam0)) / g0
                dd0 = float(np.dot(qv, d0))
                ds0 = float(np.dot(qv, gam0 + d0))
                b0 = g0 + bp0
                w0 = c - 2 * ds0 + 2 * b0
                if qb0 > 2.0 + 1e-6 and dd0 - 2 * bp0 > 1e-12 and w0 > 1e-12:
                    y0 = dd0 / (dd0 - 2 * bp0)
                    starts_mixed.append((np.log(max(w0 / (c - ds0), 1e-12)),
                                         y0, bp0, g0, qb0))
        except Exception:
            pass
    for K00 in (0.3, 0.6, 1.0):
        for y0 in (1.5, 2.5, 4.0):
            for bp0 in (0.15 * alpha, 0.5 * alpha):
                for g0 in (0.3 * alpha, 0.6 * alpha):
                    for qb0 in (2.5, 3.5, 5.0):
                        starts_mixed.append((np.log(K00), y0, bp0, g0, qb0))
    starts_dust = [(np.log(K00), y0, bp0)
                   for K00 in (0.3, 0.6, 1.0, 1.6)
                   for y0 in (1.3, 2.0, 3.5, 6.0)
                   for bp0 in (0.1 * alpha, 0.35 * alpha, 0.65 * alpha)]

    best_val, best_sol = -np.inf, None
    amax = alpha * 0.9999
    bnds_m = ([np.log(1e-4), 1.0000001, 1e-10, 1e-12, 2.0 + 1e-7],
              [np.log(50.0), 50.0, amax, alpha, min(float(Q), 40.0)])
    bnds_d = ([np.log(1e-4), 1.0000001, 1e-10], [np.log(50.0), 50.0, amax])
    for cap in (False, True):
        for x0 in starts_mixed:
            x0 = np.clip(np.asarray(x0, dtype=float), bnds_m[0], bnds_m[1])
            try:
                r = least_squares(resids_mixed, x0, args=(cap,), bounds=bnds_m,
                                  xtol=1e-14, ftol=1e-14, gtol=1e-14,
                                  max_nfev=1200)
            except Exception:
                continue
            if np.max(np.abs(r.fun)) > 1e-8:
                continue
            built = build(*r.x)
            if built is None:
                continue
            val = objective(built[0], built[1], float(r.x[2]))
            if np.isfinite(val) and val > best_val:
                best_val, best_sol = val, (built[0], built[1], float(r.x[2]),
                                           "mixed" + ("-cap" if cap else ""))
        for x0 in starts_dust:
            x0 = np.clip(np.asarray(x0, dtype=float), bnds_d[0], bnds_d[1])
            try:
                r = least_squares(resids_dust, x0, args=(cap,), bounds=bnds_d,
                                  xtol=1e-14, ftol=1e-14, gtol=1e-14,
                                  max_nfev=1200)
            except Exception:
                continue
            if np.max(np.abs(r.fun)) > 1e-8:
                continue
            built = build(r.x[0], r.x[1], r.x[2], 0.0, 2.5)
            if built is None:
                continue
            val = objective(built[0], built[1], float(r.x[2]))
            if np.isfinite(val) and val > best_val:
                best_val, best_sol = val, (built[0], built[1], float(r.x[2]),
                                           "dust" + ("-cap" if cap else ""))
    if return_details:
        if best_sol is None:
            return -np.inf, None, None, None, None
        gamv, d, bp, tag = best_sol
        return best_val, gamv, d, bp, tag
    return best_val


# ---------------------------------------------------------------------------
# 主对照
# ---------------------------------------------------------------------------

def main():
    full = "--full" in sys.argv
    cases = [(3.0, 0.87), (3.0, 0.80), (8.0, 0.60), (8.0, 0.50)]
    if full:
        cases += [(1.5, 0.99), (2.0, 0.95), (4.0, 0.79), (6.0, 0.68),
                  (10.0, 0.53), (3.0, 0.92), (8.0, 0.66)]
    print(f"{'c':>5} {'alpha':>7} {'grid g_d (s)':>13} {'KKT v1 (s)':>11} "
          f"{'KKT v2 (s)':>11} {'max':>10} {'winner':>8} {'gap':>9}")
    rows = []
    for c, a in cases:
        import time
        t0 = time.time()
        vg = DG.g_d(a, c, Q=40)
        t1 = time.time()
        v1 = DG.g_d_kkt(a, c, Q=40)
        t2 = time.time()
        v2 = g_d_kkt2(a, c, Q=40)
        t3 = time.time()
        best = max(vg, v1, v2)
        winner = "grid" if vg >= max(v1, v2) - 1e-9 else (
            "kkt1" if v1 >= v2 - 1e-9 else "kkt2")
        print(f"{c:>5} {a:>7.3f} {vg:>10.6f}({t1-t0:>4.1f}) "
              f"{v1:>8.6f}({t2-t1:>4.1f}) {v2:>8.6f}({t3-t2:>4.1f}) "
              f"{best:>10.6f} {winner:>8} {best-vg:>9.2e}")
        rows.append(dict(c=c, alpha=a, grid=float(vg), kkt1=float(v1),
                         kkt2=float(v2), best=float(best), winner=winner,
                         secs_grid=t1 - t0, secs_kkt1=t2 - t1,
                         secs_kkt2=t3 - t2))
    out = _out("firstmoment", "kkt_compare.json")
    json.dump(rows, open(out, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False, default=float)
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
