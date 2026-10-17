# -*- coding: utf-8 -*-
"""φ_fact 判决器 DE 增强版（第 44 轮）：内层 4 参数 (w,bp,wB,bpp) 用
differential_evolution 全局搜索（自带边界分支 w∈{0,1}/wB∈{0,1} 覆盖），
替代 phifact_hi 的 10 固定起点 L-BFGS-B——后者在 c≥6 漏边界解（第 44 轮诊断：
c=6 α=0.66 真 φ=4.612 vs baseline 3.894，w=0/wB=1 边界解）。

与 phifact_hi 同口径（eval_full 逐行一致），仅内层优化器不同。
"""
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from scipy.optimize import differential_evolution
from decycling.combinatorics.degcond import (
    pois_profile, split_entropy, giant_rate, dust_T2,
)
from research.secondmoment.phifact_v1 import r2_saddle, H3, tilt_profile
from research.secondmoment.phifact_hi import threshold_prof


def phifact_de(t, alpha, c, Q=40, kappa2=1.24, seed=0):
    pi = pois_profile(c, Q)
    qv = np.arange(Q + 1, dtype=float)
    nu = (1.0 - t) * alpha
    u_tot = alpha * (1.0 + t)

    def build_cands():
        cands = []
        for qu in range(0, 10):
            for fu in (0.0, 0.25, 0.5, 0.75, 1.0):
                u = threshold_prof(pi, qu, fu, u_tot)
                if u.sum() < u_tot - 1e-8:
                    continue
                for qa in range(0, 9):
                    for fa in (0.0, 0.25, 0.5, 0.75, 1.0):
                        a = threshold_prof(u, qa, fa, nu)
                        if abs(a.sum() - nu) > 1e-6:
                            continue
                        b = (u - a) / 2.0
                        if np.any(a < -1e-12) or np.any(b < -1e-12):
                            continue
                        if abs(b.sum() - t * alpha) > 1e-6:
                            continue
                        cands.append((a, b))
                a_uni = u * (nu / u_tot) if u_tot > 1e-12 else u * 0.0
                cands.append((a_uni, (u - a_uni) / 2.0))
        for K in (0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.8):
            for lgA in (-2.0, -1.0, 0.0, 1.0):
                pu = tilt_profile(pi, qv, K, 10.0 ** lgA)
                if pu.sum() < 1e-12:
                    continue
                u = pu * (u_tot / pu.sum())
                if not np.all(u <= pi + 1e-9):
                    continue
                for qa in range(0, 9):
                    for fa in (0.0, 0.25, 0.5, 0.75, 1.0):
                        a = threshold_prof(u, qa, fa, nu)
                        if abs(a.sum() - nu) > 1e-6:
                            continue
                        b = (u - a) / 2.0
                        if np.any(a < -1e-12) or np.any(b < -1e-12):
                            continue
                        cands.append((a, b))
                a_uni = u * (nu / u_tot) if u_tot > 1e-12 else u * 0.0
                cands.append((a_uni, (u - a_uni) / 2.0))
        return cands

    def eval_full(a, b, w, bp_, wB, bpp):
        a = np.clip(np.asarray(a, float), 0.0, None)
        b = np.clip(np.asarray(b, float), 0.0, None)
        if abs(a.sum() - nu) > 1e-6 or abs(b.sum() - t * alpha) > 1e-6:
            return -np.inf
        if np.any(a + 2.0 * b > pi + 1e-9):
            return -np.inf
        dprof = pi - 2.0 * b - a
        if np.any(dprof < -1e-12):
            return -np.inf
        oo = float(np.dot(qv, dprof))
        if w < -1e-12 or wB < -1e-12 or bp_ < -1e-12 or bpp < -1e-12:
            return -np.inf
        if w > 1.0 + 1e-12 or wB > 1.0 + 1e-12:
            return -np.inf
        gam = np.zeros(Q + 1)
        gam[2:] = w * a[2:]
        dA = a - gam
        vg = giant_rate(gam) if float(gam.sum()) > 1e-13 else 0.0
        t2A, _, okA = dust_T2(dA, bp_)
        if not okA or not np.isfinite(vg):
            return -np.inf
        fA = float(gam.sum()) + bp_
        P = float(np.dot(qv, a)) - 2.0 * fA
        if P < -1e-10:
            return -np.inf
        sB = wB * b
        ceB = split_entropy(sB, b - sB, b)
        t2B, _, okB = dust_T2(sB, bpp)
        if not okB or not np.isfinite(ceB):
            return -np.inf
        gQ = float(np.dot(qv, sB)) - 2.0 * bpp
        gQ_min = max(0.0, (P - oo) / 2.0)
        if gQ < gQ_min - 1e-10 or gQ > P / 2.0 + 1e-10 or gQ < -1e-10:
            return -np.inf
        gQ = max(gQ, 0.0)
        aa = max(P - 2.0 * gQ, 0.0)
        bb = max(float(np.dot(qv, b)) - gQ - 2.0 * bpp, 0.0)
        r2 = r2_saddle(aa, bb, bb, oo, c / 2.0)
        if not np.isfinite(r2):
            return -np.inf
        x = gQ / P if P > 1e-300 else 0.0
        S_tot = 0.0
        for aq, bq, dq in zip(a, b, dprof):
            for z in (aq, bq, bq, dq):
                if z > 1e-300:
                    S_tot -= z * np.log(z)
        val = (S_tot + vg + t2A + 2.0 * (ceB + t2B) + P * H3(x) + r2
               + kappa2 * t * t)
        return val

    cands = build_cands()
    if not cands:
        return -np.inf, None

    # 预筛：用 10 个固定起点粗估，取 top-3 候选
    starts = [(0.0, 0.20, 0.3, 0.05), (0.0, 0.40, 0.0, 0.0),
              (0.4, 0.10, 0.3, 0.05), (0.6, 0.16, 0.5, 0.08),
              (0.8, 0.20, 0.6, 0.12), (1.0, 0.02, 0.0, 0.0),
              (1.0, 0.24, 0.8, 0.16), (0.0, 0.0, 1.0, 0.0),
              (0.0, 0.25, 1.0, 0.085), (0.0, 0.10, 0.5, 0.05)]
    scored = []
    for a, b in cands:
        best = -np.inf
        for s0 in starts:
            v = eval_full(a, b, s0[0], s0[1], s0[2], s0[3])
            if np.isfinite(v) and v > best:
                best = v
        scored.append((best, a, b))
    scored.sort(key=lambda z: -z[0])
    top = scored[:5]

    # 内层 DE（4 参数，边界含 w∈[0,1]/wB∈[0,1]）
    bounds = [(0.0, 1.0), (0.0, nu * 0.999), (0.0, 1.0), (0.0, t * alpha)]
    best = (-np.inf, None)
    for _, a, b in top:
        def neg(x):
            v = eval_full(a, b, x[0], x[1], x[2], x[3])
            return -v if np.isfinite(v) else 1e9
        res = differential_evolution(neg, bounds, maxiter=250, tol=1e-7,
                                     popsize=20, polish=False, seed=seed,
                                     updating="immediate")
        v = -res.fun
        if np.isfinite(v) and v > best[0]:
            best = (v, dict(a=a, b=b, w=res.x[0], bp=res.x[1], wB=res.x[2],
                            bpp=res.x[3]))
    return best[0], best[1]


if __name__ == "__main__":
    import time
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0
    alpha = float(sys.argv[2]) if len(sys.argv) > 2 else 0.66
    t = float(sys.argv[3]) if len(sys.argv) > 3 else 0.2576
    t0 = time.time()
    phi, det = phifact_de(t, alpha, c)
    print(f"c={c} alpha={alpha} t={t:.4f} phi={phi:.4f} "
          f"elapsed={time.time()-t0:.1f}s")
    if det:
        print(f"  (w,bp,wB,bpp)=({det['w']:.3f},{det['bp']:.4f},"
              f"{det['wB']:.3f},{det['bpp']:.4f})")
