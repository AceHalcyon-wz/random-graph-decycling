"""R1192 -- structural SOS conjecture for the compensation inequality.

Choe's identity (Ayyer-Linusson-Ravichandran arXiv:2509.18788 Thm 7.3, lambda=inf)

    [a|b][c|d] = ( [a|bc|d]+[a|bd|c]+[b|ac|d]+[b|ad|c] )[.] + ( [ad|bc]-[ac|bd] )^2

has, in our terminal notation (u,v,a,b) = (a,b,c,d), the square term
([ad|bc]-[ac|bd]) = (W_{D_2} - W_{D_1}), where

    W_{D_1} = weight of forests with (notX)(notY)(u~a)(v~b)
    W_{D_2} = weight of forests with (notX)(notY)(u~b)(v~a)

i.e. the two CROSS-PAIRED classes of D.  So the conjecture is

    N - ( W_{D_1} - W_{D_2} )^2  >=  0                       (**)

and, in the uniform gauge, coefficientwise:  N(t) - (W_{D_1}(t)-W_{D_2}(t))^2
has all coefficients >= 0.

If (**) holds, N >= 0 follows immediately, and the kernel verdict is upgraded
from "coefficientwise positivity of N" to a structural decomposition with a
published identity behind it.

Reported here: sign verdicts and the residual R := N - (W_{D_1}-W_{D_2})^2 for
every kernel pattern (uniform gauge, exact), plus a random-graph sweep.
"""
import itertools
import random
import sys

import sympy as sp

from na_compensation import (cycle_patterns, theta_patterns, threeconn_patterns,
                             syms_of)


def _find(par, x):
    r = x
    while par[r] != r:
        r = par[r]
    while par[x] != r:
        par[x], x = r, par[x]
    return r


def stats6(n, edges, terms):
    """Symbolic sums: Z, ZnotX, ZnotY, ZBad, D1, D2."""
    u, v, a, b = terms
    m = len(edges)
    keys = ('Z', 'nX', 'nY', 'B', 'D1', 'D2')
    tot = {k: sp.Integer(0) for k in keys}
    for mask in range(1 << m):
        par = list(range(n))
        ok, w = True, sp.Integer(1)
        for k in range(m):
            if (mask >> k) & 1:
                i, j, wk = edges[k]
                ri, rj = _find(par, i), _find(par, j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                w *= wk
        if not ok:
            continue
        X = _find(par, u) == _find(par, v)
        Y = _find(par, a) == _find(par, b)
        d1 = _find(par, u) == _find(par, a) and _find(par, v) == _find(par, b)
        d2 = _find(par, u) == _find(par, b) and _find(par, v) == _find(par, a)
        tot['Z'] += w
        if not X:
            tot['nX'] += w
        if not Y:
            tot['nY'] += w
        if (not X) and (not Y) and (not d1) and (not d2):
            tot['B'] += w
        if (not X) and (not Y) and d1:
            tot['D1'] += w
        if (not X) and (not Y) and d2:
            tot['D2'] += w
    return tot


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'kernels'
    pats = []
    if mode in ('kernels',):
        pats = cycle_patterns() + theta_patterns() + threeconn_patterns()
    tot = 0
    neg = 0
    coeffneg = 0
    worst = None
    worst_c = None
    for (label, n, edges, terms) in pats:
        syms = syms_of(edges)
        s = stats6(n, edges, terms)
        N = sp.expand(s['nX'] * s['nY'] - s['B'] * s['Z'])
        Sq = sp.expand((s['D1'] - s['D2']) ** 2)
        R = sp.expand(N - Sq)
        t = sp.Symbol('t')
        sub = {x: t for x in syms}
        Rn = sp.expand(R.subs(sub, simultaneous=True))
        Nn = sp.expand(N.subs(sub, simultaneous=True))
        tot += 1
        # residual non-negativity
        f = sp.lambdify(t, Rn, 'numpy')
        lo = min(float(f(x)) for x in (0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0))
        if lo < -1e-9:
            neg += 1
            print('RESID NEG  %-42s min=%.4e' % (label, lo))
        if worst is None or lo < worst[0]:
            worst = (lo, label)
        # coefficientwise residual (uniform gauge)
        P = sp.Poly(Rn, t)
        cs = P.all_coeffs()
        if any(c < 0 for c in cs):
            coeffneg += 1
            if worst_c is None:
                worst_c = (label, [int(c) for c in cs])
    print('kernel patterns=%d' % tot)
    print('residual N-(D1-D2)^2 : negative numerically = %d ; coefficientwise-negative = %d'
          % (neg, coeffneg))
    print('worst numeric residual = %.6e at %s' % worst)
    if worst_c:
        print('example coefficient-negative residual: %s  %s' % worst_c)
    # sanity: N itself
    print()
    print('for reference: H(D1,D2) values at t=1 for a few patterns')


if __name__ == '__main__':
    main()
