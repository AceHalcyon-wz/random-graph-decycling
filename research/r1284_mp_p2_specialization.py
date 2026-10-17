# -*- coding: utf-8 -*-
"""R1284: p-specialization of the MP/Franz-Leone interpolation bracket + a classical
convexity lemma for log Z of the forest polynomial.

(A) Exact factorization of the convexity gap (the (4.3) bracket of the MP paper):
        G(x,y) := x^p - p*x*y^(p-1) + (p-1)*y^p
                = (x-y)^2 * sum_{k=0}^{p-2} (k+1) x^(p-2-k) y^k      (p even)
    Verified symbolically for p = 2,4,6,8,10.  For p = 2 this is literally (x-y)^2.

(B) log Z(theta) is convex in theta = log w (sum-of-exponentials of linear forms):
    Z(theta) = sum_F exp(<1_F, theta>)  =>  Hessian = Cov(1_F) >= 0 (PSD),
    gradient = edge marginals P[e in F].
    Numeric sanity check on C4 and K4 at random theta.

ASCII only.  Run: python research/r1284_mp_p2_specialization.py
"""
import itertools
from fractions import Fraction as Fr

import sympy as sp


def main():
    print("[A] convexity-gap factorization, even p")
    x, y = sp.symbols("x y", positive=True)
    for p in (2, 4, 6, 8, 10):
        G = x ** p - p * x * y ** (p - 1) + (p - 1) * y ** p
        cand = (x - y) ** 2 * sum((k + 1) * x ** (p - 2 - k) * y ** k
                                  for k in range(p - 1))
        d = sp.expand(G - cand)
        print("   p=%2d  residual=%s  %s" % (p, d, "PASS" if d == 0 else "FAIL"))

    print("[B] log Z convexity check (forest polynomial), random log-weights")
    import random
    random.seed(0)

    def check_graph(n, edges, name):
        m = len(edges)
        forests = []
        for r in range(m + 1):
            for F in itertools.combinations(range(m), r):
                par = list(range(n))
                def find(z):
                    while par[z] != z:
                        z = par[z]
                    return z
                ok = True
                for ei in F:
                    i, j = edges[ei]
                    ri, rj = find(i), find(j)
                    if ri == rj:
                        ok = False
                        break
                    par[ri] = rj
                if ok:
                    forests.append(F)
        th = [random.uniform(-2, 2) for _ in range(m)]

        def logZ(t):
            ms = [sum(t[e] for e in F) for F in forests]
            M = max(ms)
            import math
            return M + math.log(sum(math.exp(v - M) for v in ms))

        def marg(t):
            import math
            ms = [sum(t[e] for e in F) for F in forests]
            M = max(ms)
            w = [math.exp(v - M) for v in ms]
            Sw = sum(w)
            return [sum(wi for wi, F in zip(w, forests) if e in F) / Sw for e in range(m)]

        # finite-difference Hessian
        h = 1e-4
        H = [[0.0] * m for _ in range(m)]
        for i in range(m):
            for j in range(m):
                tp = list(th); tp[i] += h; tp[j] += h
                tm = list(th); tm[i] += h; tm[j] -= h
                tn = list(th); tn[i] -= h; tn[j] += h
                tq = list(th); tq[i] -= h; tq[j] -= h
                H[i][j] = (logZ(tp) - logZ(tm) - logZ(tn) + logZ(tq)) / (4 * h * h)
        import numpy as np
        ev = np.linalg.eigvalsh(np.array(H))
        # gradient vs marginals
        g = [(logZ([th[e] + h if e == i else th[e] for e in range(m)])
              - logZ([th[e] - h if e == i else th[e] for e in range(m)])) / (2 * h)
             for i in range(m)]
        mg = marg(th)
        gerr = max(abs(a - b) for a, b in zip(g, mg))
        print("   [%s] m=%d  min eig(H)=%+.3e (>=-1e-6: %s)  max|grad-marg|=%.2e"
              % (name, m, ev.min(), ev.min() > -1e-6, gerr))

    check_graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)], "C4")
    check_graph(4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)], "K4")
    print("   (Hessian = edge-indicator covariance matrix, PSD by construction)")


if __name__ == "__main__":
    main()
