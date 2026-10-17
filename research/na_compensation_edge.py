"""R1191 -- the "edgewise log-monotonicity" route (candidate complete proof).

R := Z_notX * Z_notY / (Z_BAD * Z).  Since every Z_A is LINEAR in each single
edge weight w_e, and R = 1 at w == 0, it suffices for R >= 1 (i.e. the
compensation inequality) that

    d/dw_e log R  =  ZnotX(e)/ZnotX + ZnotY(e)/ZnotY - ZBAD(e)/ZBAD - Z(e)/Z  >= 0

for every edge e, where Z_A(e) := d Z_A / d w_e = Z_A(H/e) (forests using e).
Written as conditional probabilities this says

    mu_{notX}[e] + mu_{notY}[e]  >=  mu_{BAD}[e] + mu[e].

This script tests it on the kernel families and on random graphs, exactly
(sympy) on kernels and numerically elsewhere.
"""
import random
import sys

import sympy as sp

from na_compensation import (cycle_patterns, theta_patterns, threeconn_patterns,
                             forest_stats, syms_of, delete_edge, contract_edge)


def edge_readout(n, edges, terms, k):
    """Return (values at w=1, symbolic expression) of the four ratios' G-function."""
    _, ed = delete_edge(n, edges, k)
    nc, ec, tc = contract_edge(n, edges, k, terms)
    s0 = forest_stats(n, ed, terms)
    s1 = forest_stats(nc, ec, tc)
    syms = syms_of(ed)
    one = {x: sp.Integer(1) for x in syms}
    vals = {}
    for key, name in (('ZnotX', 'nX'), ('ZnotY', 'nY'), ('ZBad', 'B'), ('Z', 'Z')):
        a0 = s0[key].subs(one)
        a1 = s1[key].subs(one)
        vals[name] = (a0, a1)
    return vals


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'kernels'
    pats = (cycle_patterns() + theta_patterns() + threeconn_patterns()
            if mode == 'kernels' else [])
    bad = 0
    tot = 0
    worst = None
    for (label, n, edges, terms) in pats:
        for k in range(len(edges)):
            tot += 1
            v = edge_readout(n, edges, terms, k)
            g = 0.0
            for key in ('nX', 'nY'):
                a0, a1 = v[key]
                g += float(a1) / float(a0) if a0 else 0.0
            for key in ('B', 'Z'):
                a0, a1 = v[key]
                g -= float(a1) / float(a0) if a0 else 0.0
            if worst is None or g < worst[0]:
                worst = (g, label, k)
            if g < -1e-12:
                bad += 1
                if bad <= 10:
                    print('EDGE-NEG  %-42s edge#%d  G=%.6f' % (label, k, g))
    print('kernel edge-checks=%d  negative=%d' % (tot, bad))
    if worst:
        print('worst G = %.6f at %s edge#%d' % worst)

    # random figures
    rng = random.Random(7)
    from na_compensation_scan import rand_graph, stats as numstats
    neg = 0
    tot2 = 0
    worst2 = None
    for _ in range(1500):
        n, edges = rand_graph(rng, nmax=7, mmax=10)
        m = len(edges)
        terms = tuple(rng.randrange(n) for _ in range(4))
        w = [10 ** rng.uniform(-2, 1.0) for _ in range(m)]
        s0 = numstats(n, edges, terms, w)
        for k in range(m):
            ed = [e for t, e in enumerate(edges) if t != k]
            nc, ec, tc = contract_edge(n, edges, k, terms)
            if (not ec) or max(max(e_[0], e_[1]) for e_ in ec) >= nc:
                continue
            s1 = numstats(nc, ec, tc, w)
            tot2 += 1
            g = 0.0
            for key, kk in (('ZnX', 'nX'), ('ZnY', 'nY')):
                if s0[key] > 0:
                    g += s1[key] / s0[key]
            for key in ('ZB', 'Z'):
                if s0[key] > 0:
                    g -= s1[key] / s0[key]
            if worst2 is None or g < worst2[0]:
                worst2 = (g, n, edges, terms, k)
            if g < -1e-9:
                neg += 1
    print('random edge-checks=%d  negative=%d  worst G=%.6g'
          % (tot2, neg, worst2[0] if worst2 else float('nan')))


if __name__ == '__main__':
    main()
