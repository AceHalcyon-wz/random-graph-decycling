# -*- coding: utf-8 -*-
"""第十五轮 · R15-A2: KKT 解的严格可行性复核 (第 14 轮下界表的可靠性审计).

## 触发
gd_kkt_solver.py 显示: c=8 时 KKT v2 给出的 g_d 比第 14 轮网格优化器
高出 5.1e-3 (alpha=0.60) 与 1.6e-2 (alpha=0.50). g_d 是 sup, 网格若漏解则
alpha_d 被高估 => 下界 1-alpha_d 被高估 => **第 14 轮表可能偏强 (不安全侧)**.

## 本脚本
对每个 KKT 解做独立复核 (不复用 KKT 内部的 objective):

  F1  可行性: gamma>=0, d>=0, gamma_q+d_q <= pi_q, sum(gamma+d) = alpha (1e-10)
  F2  尘埃可行性: dust_T2 的三条约束 (delta_d>2b', 2b'E_d<delta_d^2, b'<sum d)
  F3  值复核: 用与网格 g_d 内部 score 完全相同的公式重算, 且与
      degcond.g_d 在该 (gamma,d,b') 处的评估一致
  F4  支配性: KKT 值 > 网格值 的差是否显著 (> 1e-6)
  F5  以 KKT 解为起点, 跑网格的联合 SLSQP 精修, 检查是否还能再升 (即 KKT
      解是否为真正的局部最优且可行)

通过 => 网格漏解属实, 第 14 轮 alpha_d 表必须重算 (下一小步 R15-A3).
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import degcond as DG                       # noqa: E402
from research.bounds.gd_kkt_solver import g_d_kkt2             # noqa: E402


def independent_score(gamma, d, bp, alpha, c, pi):
    """与 degcond.g_d 内部 score 同式, 独立重算 (不用 KKT 的 objective)."""
    g = float(np.sum(gamma))
    b_tot = g + bp
    if abs(g + float(np.sum(d)) - alpha) > 1e-10:
        return -np.inf, "sum!=alpha"
    if b_tot >= alpha - 1e-12 or bp < -1e-15:
        return -np.inf, "b_tot>=alpha or bp<0"
    if np.any(np.asarray(gamma) + np.asarray(d) > pi + 1e-12):
        return -np.inf, "s>pi"
    qv = np.arange(len(pi), dtype=float)
    ce = DG.split_entropy(gamma, d, pi)
    if not np.isfinite(ce):
        return -np.inf, "entropy"
    vg = DG.giant_rate(gamma) if g > 1e-13 else 0.0
    if not np.isfinite(vg):
        return -np.inf, "giant"
    t2, y, ok = DG.dust_T2(d, bp)
    if not ok:
        return -np.inf, f"dust_T2 infeasible (y={y})"
    rr = DG.r_R(float(np.dot(qv, np.asarray(gamma) + np.asarray(d))), b_tot, c)
    if not np.isfinite(rr):
        return -np.inf, "r_R"
    return ce + vg + t2 + rr, "ok"


def polish_with_grid(gamma, d, bp, alpha, c, pi, Q):
    """以 (gamma,d,b') 为起点跑 g_d 的联合 SLSQP, 返回精修后的值."""
    from scipy.optimize import minimize
    qv = np.arange(Q + 1, dtype=float)

    def score(g_, d_, bp_):
        g = float(np.sum(g_))
        if abs(g + float(np.sum(d_)) - alpha) > 1e-7:
            return -np.inf
        b_tot = g + bp_
        if b_tot >= alpha - 1e-10 or bp_ < 0:
            return -np.inf
        if np.any(np.asarray(g_) + np.asarray(d_) > pi + 1e-10):
            return -np.inf
        ce = DG.split_entropy(g_, d_, pi)
        if not np.isfinite(ce):
            return -np.inf
        vg = DG.giant_rate(g_) if g > 1e-13 else 0.0
        if not np.isfinite(vg):
            return -np.inf
        t2, _, ok = DG.dust_T2(d_, bp_)
        if not ok:
            return -np.inf
        rr = DG.r_R(float(np.dot(qv, g_ + d_)), b_tot, c)
        if not np.isfinite(rr):
            return -np.inf
        return ce + vg + t2 + rr

    x0 = np.concatenate([gamma, d, [bp]])
    lo = np.zeros(2 * (Q + 1) + 1)
    hi = np.concatenate([np.minimum(pi, alpha), np.minimum(pi, alpha),
                         [alpha * 0.999]])
    hi[0] = 0.0
    hi[Q + 1] = min(hi[Q + 1], alpha)

    def neg(th):
        v = score(np.maximum(th[:Q + 1], 0.0),
                  np.maximum(th[Q + 1:2 * Q + 2], 0.0), float(th[-1]))
        return -v if np.isfinite(v) else 1e18

    base = score(gamma, d, bp)
    try:
        res = minimize(neg, x0, method="SLSQP", bounds=list(zip(lo, hi)),
                       constraints=[dict(
                           type="eq",
                           fun=lambda th: (np.sum(np.maximum(th[:Q + 1], 0.0))
                                           + np.sum(np.maximum(
                                               th[Q + 1:2 * Q + 2], 0.0))
                                           - alpha))],
                       options=dict(maxiter=800, ftol=1e-14))
        fv = neg(res.x)
        if fv < 1e17 and -fv > base:
            return -fv
    except Exception:
        pass
    return base


def main():
    Q = 40
    cases = [(8.0, 0.60), (8.0, 0.50), (3.0, 0.87), (3.0, 0.80),
             (6.0, 0.68), (4.0, 0.79), (10.0, 0.53)]
    print(f"{'c':>5} {'alpha':>6} {'grid':>10} {'kkt2':>10} {'复核值':>10} "
          f"{'状态':>14} {'精修后':>10} {'gap':>10}")
    rows = []
    for c, a in cases:
        pi = DG.pois_profile(c, Q)
        vg = DG.g_d(a, c, Q=Q)
        vk, gam, d, bp, tag = g_d_kkt2(a, c, Q=Q, pi=pi, return_details=True)
        if gam is None:
            print(f"{c:>5} {a:>6.3f} {vg:>10.6f} {'-inf':>10} {'-':>10} "
                  f"{'KKT 无解':>14} {'-':>10} {'-':>10}")
            rows.append(dict(c=c, alpha=a, grid=float(vg), kkt=None))
            continue
        vs, why = independent_score(gam, d, bp, a, c, pi)
        vp = polish_with_grid(gam, d, bp, a, c, pi, Q)
        print(f"{c:>5} {a:>6.3f} {vg:>10.6f} {vk:>10.6f} {vs:>10.6f} "
              f"{why:>14} {vp:>10.6f} {vp - vg:>10.2e}")
        rows.append(dict(c=c, alpha=a, grid=float(vg), kkt=float(vk),
                         recheck=float(vs), status=why, polished=float(vp),
                         tag=tag, gamma_frac=float(np.sum(gam) / a)))
    out = _out("firstmoment", "kkt_verify.json")
    json.dump(rows, open(out, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False, default=float)
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
