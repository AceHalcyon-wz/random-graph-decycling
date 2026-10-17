# -*- coding: utf-8 -*-
"""第十五轮开局 · KKT 平稳性核验 (第 14 轮下一步 #1 的第一步).

对 g_d 的优化器解 (gamma, d, b') 在完整变分空间中做一阶平稳性检查:
对每个自由坐标做 +/-h 扰动 (投影回可行域), 检查中心点的值是否 >= 邻域
最大值 - 容差. 通过 => 该解是完整变分的局部最优 (不止结构族内),
强化"结构族上确界 ≈ 完整上确界"的覆盖论证.

用法: python research/bounds/gd_kkt_check.py [c alpha ...]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import degcond as DG   # noqa: E402


def kkt_check(c, alpha, h=2e-4, tol=2e-4):
    v, gam, d, bp = DG.g_d(alpha, c, return_details=True)
    if gam is None:
        print(f"c={c} α={alpha}: 无解")
        return None
    Q = len(d) - 1
    pi = DG.pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)

    def score_full(gam_, d_, bp_):
        return _score(gam_, d_, bp_, alpha, c, pi, qv)

    center = score_full(gam, d, bp)
    worst_gain = 0.0
    worst_coord = None
    # 逐坐标: gamma_q (含端点投影), d_q, bp
    for name, vec, idx in (("gamma", gam, None), ("d", d, None)):
        for q in range(Q + 1):
            if vec[q] <= 0:
                continue        # 边界坐标 (KKT 只需单向)
            for sgn in (+1, -1):
                g2, d2 = gam.copy(), d.copy()
                tgt = g2 if name == "gamma" else d2
                old = tgt[q]
                new = old + sgn * h
                # 投影: gamma+d <= pi, >= 0; gamma[0]=0
                if name == "gamma" and q == 0:
                    continue
                cap = pi[q] - (d2[q] if name == "gamma" else g2[q])
                new = min(max(new, 0.0), cap)
                if abs(new - old) < h * 0.5:
                    continue
                tgt[q] = new
                # 重新配平 sum = alpha: 从 slack 最大的另一坐标补/扣
                deficit = alpha - float(g2.sum() + d2.sum())
                coords = [(i, d2 if name != "d" or i != q else None)
                          for i in range(Q + 1)]
                repaired = False
                order = np.argsort(-(pi - g2 - d2)) if deficit > 0 else \
                    np.argsort(-(d2 if name == "gamma" else g2))
                for i in (order if deficit > 0 else order):
                    if i == q:
                        continue
                    if deficit > 1e-15:
                        slack = pi[i] - g2[i] - d2[i]
                        add = min(slack, deficit)
                        if add > 0:
                            d2[i] += add
                            deficit -= add
                    elif deficit < -1e-15:
                        src = d2 if name == "gamma" else g2
                        cut = min(src[i], -deficit)
                        if cut > 0:
                            (d2 if name == "gamma" else g2)[i] -= cut
                            deficit += cut
                    if abs(deficit) < 1e-14:
                        repaired = True
                        break
                if not repaired or abs(deficit) > 1e-9:
                    continue
                v2 = score_full(g2, d2, bp)
                if np.isfinite(v2) and v2 - center > worst_gain:
                    worst_gain = v2 - center
                    worst_coord = (name, q, sgn, v2 - center)
    # bp 坐标
    for sgn in (+1, -1):
        bp2 = bp + sgn * h
        if bp2 <= 0 or float(gam.sum()) + bp2 >= alpha - 1e-10:
            continue
        v2 = score_full(gam, d, bp2)
        if np.isfinite(v2) and v2 - center > worst_gain:
            worst_gain = v2 - center
            worst_coord = ("bp", sgn, v2 - center)
    ok = worst_gain < tol
    print(f"c={c} α={alpha}: g_d={center:+.6f}  邻域最大增益 "
          f"{worst_gain:+.2e} (h={h})  "
          f"{'KKT-PASS' if ok else 'KKT-FAIL ' + str(worst_coord)}")
    return dict(c=c, alpha=alpha, g_d=center, worst_gain=worst_gain,
                ok=bool(ok))


def _score(gam, d, bp, alpha, c, pi, qv):
    from math import log
    g = float(np.sum(gam))
    if abs(g + float(np.sum(d)) - alpha) > 1e-7 or bp <= 0:
        return -np.inf
    b_tot = g + bp
    if b_tot >= alpha - 1e-10:
        return -np.inf
    if np.any(np.asarray(gam) + np.asarray(d) > pi + 1e-10):
        return -np.inf
    ce = DG.split_entropy(gam, d, pi)
    if not np.isfinite(ce):
        return -np.inf
    vg = DG.giant_rate(gam) if g > 1e-13 else 0.0
    if not np.isfinite(vg):
        return -np.inf
    t2, _, ok = DG.dust_T2(d, bp)
    if not ok:
        return -np.inf
    delta_s = float(np.dot(qv, np.asarray(gam) + np.asarray(d)))
    rr = DG.r_R(delta_s, b_tot, c)
    if not np.isfinite(rr):
        return -np.inf
    return ce + vg + t2 + rr


def main():
    pairs = []
    args = [float(x) for x in sys.argv[1:]]
    for i in range(0, len(args), 2):
        pairs.append((args[i], args[i + 1]))
    if not pairs:
        pairs = [(3.0, 0.87), (4.0, 0.79), (8.0, 0.60)]
    for c, a in pairs:
        kkt_check(c, a)


if __name__ == "__main__":
    main()
