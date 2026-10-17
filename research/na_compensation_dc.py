"""R1191 -- does the deletion-contraction cross term M carry non-negative
coefficients in the uniform gauge?

If  N(H) = N(H-e) + t*M + t^2*N(H/e)  with t the common edge weight, and if
M (a polynomial in t with integer coefficients) has all coefficients >= 0,
then coefficientwise non-negativity of N propagates by induction on |E|,
with the empty graph as base case (N = 0).  This script tests M's coefficients
on every kernel pattern and every edge.
"""
import sys

import sympy as sp

from na_compensation import (cycle_patterns, theta_patterns, threeconn_patterns,
                             forest_stats, syms_of, delete_edge, contract_edge)


def M_poly(n, edges, terms, k):
    _, ed = delete_edge(n, edges, k)
    nc, ec, tc = contract_edge(n, edges, k, terms)
    s0 = forest_stats(n, ed, terms)
    s1 = forest_stats(nc, ec, tc)
    M = sp.expand(s0['ZnotX'] * s1['ZnotY'] + s1['ZnotX'] * s0['ZnotY']
                  - s0['ZBad'] * s1['Z'] - s1['ZBad'] * s0['Z'])
    syms = set(syms_of(ed)) | set(syms_of(ec))
    t = sp.Symbol('t')
    M = sp.expand(M.subs({x: t for x in syms}, simultaneous=True))
    return sp.Poly(M, t)


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else 'kernels'
    pats = []
    if which in ('kernels', 'cycle'):
        pats += cycle_patterns()
    if which in ('kernels', 'theta'):
        pats += theta_patterns()
    if which in ('kernels', '3conn'):
        pats += threeconn_patterns()
    neg = 0
    tot = 0
    worst = None
    for (label, n, edges, terms) in pats:
        for k in range(len(edges)):
            tot += 1
            P = M_poly(n, edges, terms, k)
            cs = [int(c) for c in P.all_coeffs()]
            if min(cs) < 0:
                neg += 1
                if neg <= 12:
                    print('M NEG  %-40s edge#%d  coeffs(t^0..)=%s'
                          % (label, k, cs[::-1]))
            if worst is None or min(cs) < worst[0]:
                worst = (min(cs), label, k, cs[::-1])
    print('edges tested=%d   M with negative coefficient=%d' % (tot, neg))
    print('worst M min coefficient %d at %s edge#%d ; coeffs=%s' % worst)
    return


if __name__ == '__main__':
    main()
