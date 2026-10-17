"""R1193 -- deletion-contraction recursion for the residual R.

Since every class sum is linear in a single edge weight, and N satisfies
N(H)=N(H-e)+t*M_N+t^2*N(H/e) with M_N the cross term, the residual
R := N - (D1-D2)^2 satisfies the SAME shape of recursion

    R(H) = R(H-e) + t*M_R + t^2 * R(H/e),
    M_R  = M_N - 2*(D1-D2)(H-e)*(D1-D2)(H/e).

Base case: H with no edges gives N = 0 and D1 = D2 = 0, hence R = 0.
Therefore  R >= 0  (coefficientwise) follows by induction on |E| **iff**
M_R has non-negative coefficients.

This script computes M_R exactly for every kernel pattern and every edge and
decides the coefficients.
"""
import sys

import sympy as sp

from na_compensation import (cycle_patterns, theta_patterns, threeconn_patterns,
                             syms_of, delete_edge, contract_edge)
from na_compensation_sos import stats6

T = sp.Symbol('t')


def R_of(n, edges, terms):
    s = stats6(n, edges, terms)
    N = sp.expand(s['nX'] * s['nY'] - s['B'] * s['Z'])
    Sq = sp.expand((s['D1'] - s['D2']) ** 2)
    return sp.expand(N - Sq), s


def M_R(n, edges, terms, k):
    syms = syms_of(edges)
    sub = {x: T for x in syms}
    R0, _ = R_of(n, edges, terms)
    R0 = sp.expand(R0.subs(sub, simultaneous=True))
    _, ed = delete_edge(n, edges, k)
    Rm, _ = R_of(n, ed, terms)
    Rm = sp.expand(Rm.subs(sub, simultaneous=True))
    nc, ec, tc = contract_edge(n, edges, k, terms)
    Rp, _ = R_of(nc, ec, tc)
    Rp = sp.expand(Rp.subs(sub, simultaneous=True))
    num = sp.expand(R0 - Rm - T ** 2 * Rp)
    q, rem = sp.div(num, T)
    assert rem == 0, (n, edges, terms, k)
    return sp.expand(q)


def main():
    pats = cycle_patterns() + theta_patterns() + threeconn_patterns()
    tot = neg = zeroc = 0
    examples = []
    for (label, n, edges, terms) in pats:
        for k in range(len(edges)):
            tot += 1
            MR = M_R(n, edges, terms, k)
            if MR == 0:
                zeroc += 1
                continue
            cs = sp.Poly(MR, T).all_coeffs()
            if any(c < 0 for c in cs):
                neg += 1
                if len(examples) < 8:
                    examples.append((label, k, [int(c) for c in cs][::-1]))
    print('kernel edge-checks = %d ; M_R == 0 : %d ; M_R with negative coeff : %d'
          % (tot, zeroc, neg))
    for (lab, k, cs) in examples:
        print('  NEG  %-42s edge#%d  coeffs=%s' % (lab, k, cs))


if __name__ == '__main__':
    main()
