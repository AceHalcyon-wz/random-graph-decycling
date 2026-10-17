# -*- coding: utf-8 -*-
"""精度压实版判决器（第 38 轮）：外层 top-3 候选 + 内层 8 起点 + 候选邻域精修 +
严格 tol，目标把 φ 的绝对不确定度压到 <0.05（差式判据精度预算的第一步）。

复用 phifact_v1 的组件（r2_saddle / H3 / tilt_profile / giant_rate / dust_T2 /
split_entropy / pois_profile）。
"""
import math
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from scipy.optimize import minimize

from decycling.combinatorics.degcond import (
    pois_profile, split_entropy, giant_rate, dust_T2,
)
from research.secondmoment.phifact_v1 import r2_saddle, H3, tilt_profile


def threshold_prof(pi, qstar, frac, total):
    s = np.zeros_like(pi)
    rem = total
    for q in range(qstar + 1):
        tt = min(pi[q], rem)
        s[q] = tt
        rem -= tt
    s[qstar + 1] = min(pi[qstar + 1] * frac, rem)
    return s


def phifact_hi(t, alpha, c, Q=40, kappa2=1.24):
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
                        cands.append((a, b, qu, fu, qa, fa))
                a_uni = u * (nu / u_tot) if u_tot > 1e-12 else u * 0.0
                cands.append((a_uni, (u - a_uni) / 2.0, qu, fu, -1, -1.0))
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
                        cands.append((a, b, -1, lgA, qa, fa))
                a_uni = u * (nu / u_tot) if u_tot > 1e-12 else u * 0.0
                cands.append((a_uni, (u - a_uni) / 2.0, -1, lgA, -1, -1.0))
        return cands

    def eval_full(a, b, w, bp_, wB, bpp):
        a = np.clip(np.asarray(a, float), 0.0, None)
        b = np.clip(np.asarray(b, float), 0.0, None)
        if abs(a.sum() - nu) > 1e-6 or abs(b.sum() - t * alpha) > 1e-6:
            return -np.inf, None
        if np.any(a + 2.0 * b > pi + 1e-9):
            return -np.inf, None
        dprof = pi - 2.0 * b - a
        if np.any(dprof < -1e-12):
            return -np.inf, None
        oo = float(np.dot(qv, dprof))
        if w < -1e-12 or wB < -1e-12 or bp_ < -1e-12 or bpp < -1e-12:
            return -np.inf, None
        if w > 1.0 + 1e-12 or wB > 1.0 + 1e-12:
            return -np.inf, None
        gam = np.zeros(Q + 1)
        gam[2:] = w * a[2:]
        dA = a - gam
        vg = giant_rate(gam) if float(gam.sum()) > 1e-13 else 0.0
        t2A, _, okA = dust_T2(dA, bp_)
        if not okA or not np.isfinite(vg):
            return -np.inf, None
        fA = float(gam.sum()) + bp_
        P = float(np.dot(qv, a)) - 2.0 * fA
        if P < -1e-10:
            return -np.inf, None
        sB = wB * b
        ceB = split_entropy(sB, b - sB, b)
        t2B, _, okB = dust_T2(sB, bpp)
        if not okB or not np.isfinite(ceB):
            return -np.inf, None
        gQ = float(np.dot(qv, sB)) - 2.0 * bpp
        gQ_min = max(0.0, (P - oo) / 2.0)
        if gQ < gQ_min - 1e-10 or gQ > P / 2.0 + 1e-10 or gQ < -1e-10:
            return -np.inf, None
        gQ = max(gQ, 0.0)
        aa = max(P - 2.0 * gQ, 0.0)
        bb = max(float(np.dot(qv, b)) - gQ - 2.0 * bpp, 0.0)
        r2 = r2_saddle(aa, bb, bb, oo, c / 2.0)
        if not np.isfinite(r2):
            return -np.inf, None
        x = gQ / P if P > 1e-300 else 0.0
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

    top = []
    for cand in build_cands():
        a0, b0 = cand[0], cand[1]
        for w0 in (0.0, 0.2, 0.35, 0.6, 0.85, 1.0):
            for bp0 in (0.06, 0.14, 0.20):
                for wB0 in (0.1, 0.4, 0.7):
                    v, det = eval_full(a0, b0, w0, bp0 * nu, wB0,
                                       0.1 * t * alpha)
                    if np.isfinite(v):
                        top.append((v, det, cand))
    if not top:
        return -np.inf, None
    top.sort(key=lambda z: -z[0])
    top = top[:3]

    bnds = [(0.0, 1.0), (0.0, nu * 0.999), (0.0, 1.0), (0.0, t * alpha)]
    starts_in = [(0.0, 0.20, 0.3, 0.05), (0.0, 0.40, 0.0, 0.0),
                 (0.4, 0.10, 0.3, 0.05), (0.6, 0.16, 0.5, 0.08),
                 (0.8, 0.20, 0.6, 0.12), (1.0, 0.02, 0.0, 0.0),
                 (1.0, 0.24, 0.8, 0.16), (0.5, 0.06, 0.2, 0.03),
                 (0.7, 0.12, 0.4, 0.06), (0.2, 0.30, 0.1, 0.02)]
    best = (-np.inf, None)
    for _, det0, cand in top:
        a0, b0 = det0["a"], det0["b"]
        near = [cand]
        qu, fu, qa, fa = cand[2], cand[3], cand[4], cand[5]
        if qa >= 0:
            for qa2 in (max(0, qa - 1), qa, min(8, qa + 1)):
                for fa2 in (max(0.0, fa - 0.125), fa, min(1.0, fa + 0.125)):
                    u = threshold_prof(pi, qu, fu, u_tot)
                    a2 = threshold_prof(u, qa2, fa2, nu)
                    if abs(a2.sum() - nu) > 1e-6:
                        continue
                    b2 = (u - a2) / 2.0
                    if np.any(a2 < -1e-12) or np.any(b2 < -1e-12):
                        continue
                    near.append((a2, b2, qu, fu, qa2, fa2))
        for cand2 in near:
            a2, b2 = cand2[0], cand2[1]

            def neg_in(x):
                v, _ = eval_full(a2, b2, x[0], x[1], x[2], x[3])
                return -v if np.isfinite(v) else 1e9

            for s0 in starts_in + [(det0["w"], det0["bp"], det0["wB"],
                                    det0["bpp"])]:
                try:
                    r = minimize(neg_in, np.asarray(s0, float),
                                 method="L-BFGS-B", bounds=bnds,
                                 options=dict(maxiter=5000, ftol=1e-15,
                                              gtol=1e-9, eps=1e-9))
                except Exception:
                    continue
                v, det = eval_full(a2, b2, r.x[0], r.x[1], r.x[2], r.x[3])
                if np.isfinite(v) and v > best[0]:
                    best = (v, det)
    return best[0], best[1]
