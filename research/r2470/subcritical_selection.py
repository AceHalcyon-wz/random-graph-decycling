#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Maximum vertex mass from degree-dependent selection with subcritical induced core."""
import math
import numpy as np
from scipy.optimize import minimize


def pois_weights(c, K=200):
    from scipy.stats import poisson
    return poisson.pmf(np.arange(K + 1), c)


def metrics(q, p, c):
    k = np.arange(len(p))
    kq = k * q
    kkq = k * (k - 1) * q
    kappa = float(p @ q)
    m1 = float(p @ kq)
    m2 = float(p @ kkq)
    r = m1 / c
    if m1 <= 1e-15 or kappa <= 1e-15:
        return kappa, r, 0.0, 0.0
    R = r * m2 / m1
    e = c * r * r / 2
    return kappa, r, R, e


def optimize(c):
    p = pois_weights(c)
    K = len(p)
    # q_k=1 below threshold L, fraction t at L, 0 above. Scan L and solve R=1 for t.
    best = None
    for L in range(0, 30):
        base = np.zeros(K)
        base[:L] = 1.0
        # include degree L fraction t; degrees <L selected, >L not
        def fun(t):
            q = base.copy(); q[L] = t
            return metrics(q, p, c)[2] - 1
        lo, hi = 0.0, 1.0
        if fun(1.0) < 0:
            t = 1.0
        elif fun(0.0) > 0:
            continue
        else:
            for _ in range(80):
                mid = (lo + hi) / 2
                if fun(mid) > 0:
                    hi = mid
                else:
                    lo = mid
            t = (lo + hi) / 2
        q = base.copy(); q[L] = t
        met = metrics(q, p, c)
        # take slightly subcritical t*(1-1e-7) for strict R<1
        q2 = base.copy(); q[L] = t * (1 - 1e-7)
        met2 = metrics(q2, p, c)
        if best is None or met2[0] > best[0]:
            best = (met2[0], L, t, met2, met)
    return best


def main():
    for c in (1.5, 2, 3, 4, 6, 8, 10):
        best = optimize(c)
        kap, L, t, met, metcrit = best
        print(f"c={c}: kappa_sub={kap:.8f} E0<={1-kap:.8f} L={L} t={t:.6f} "
              f"r={met[1]:.5f} R={met[2]:.8f} e/n={met[3]:.5f} "
              f"critical kappa={metcrit[0]:.8f} R={metcrit[2]:.6f}")


if __name__ == "__main__":
    main()
