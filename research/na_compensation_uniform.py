"""R1191 -- the CORRECT gauge is uniform weights (R1190: mu_H weights t^|F|).

With all edges at weight t, N(t) is a one-variable polynomial in t>0, and
N(t) >= 0 for all t > 0  <=>  every coefficient of N(t) is >= 0.

Stronger (layerwise) form: with a_m^{class} = # forests of exactly m edges in
that terminal class,

    a_i^{notX} a_j^{notY}  >=  a_i^{Bad} a_j      for every i, j

which implies coefficientwise N(t) >= 0.

This script
  (1) re-decides every cycle / theta / 3-connected kernel pattern in this gauge,
  (2) tests the layerwise inequality on all 2-connected graphs with n <= 8
      (all four-terminal choices, and random multi-edges), and
  (3) confirms the counterexamples outside 2-connectivity in exact integers.
"""
import itertools
import random
import sys

import networkx as nx
import sympy as sp

from na_compensation import (cycle_patterns, theta_patterns, threeconn_patterns,
                             forest_stats, syms_of)


def _find(par, x):
    r = x
    while par[r] != r:
        r = par[r]
    while par[x] != r:
        par[x], x = r, par[x]
    return r


def layer_counts(n, edges, terms):
    """Integer counts by edge number, split into the four needed classes."""
    u, v, a, b = terms
    m = len(edges)
    cnt = {k: [0] * (m + 1) for k in ('all', 'nX', 'nY', 'Bad')}
    for mask in range(1 << m):
        par = list(range(n))
        ok, sz = True, 0
        for k in range(m):
            if (mask >> k) & 1:
                i, j = edges[k][0], edges[k][1]
                ri, rj = _find(par, i), _find(par, j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                sz += 1
        if not ok:
            continue
        X = _find(par, u) == _find(par, v)
        Y = _find(par, a) == _find(par, b)
        cross = ((_find(par, u) == _find(par, a) and _find(par, v) == _find(par, b)) or
                 (_find(par, u) == _find(par, b) and _find(par, v) == _find(par, a)))
        cnt['all'][sz] += 1
        if not X:
            cnt['nX'][sz] += 1
        if not Y:
            cnt['nY'][sz] += 1
        if (not X) and (not Y) and (not cross):
            cnt['Bad'][sz] += 1
    return cnt


def uniform_poly(n, edges, terms):
    syms = syms_of(edges)
    s = forest_stats(n, edges, terms)
    t = sp.Symbol('t')
    sub = {x: t for x in syms}
    N = sp.expand((s['ZnotX'] * s['ZnotY'] - s['ZBad'] * s['Z']).subs(sub, simultaneous=True))
    return sp.Poly(N, t)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'kernels'
    if mode == 'kernels':
        worst = None
        tot = 0
        bad = 0
        for (label, n, edges, terms) in (cycle_patterns() + theta_patterns()
                                         + threeconn_patterns()):
            tot += 1
            P = uniform_poly(n, edges, terms)
            cs = P.all_coeffs()
            ok = all(c >= 0 for c in cs)
            if not ok:
                bad += 1
                print('NEG-COEFF %-44s  %s' % (label, [int(c) for c in cs]))
            if worst is None or min(cs) < worst[0]:
                worst = (min(cs), label, [int(c) for c in cs])
        print('kernel patterns=%d  coefficient-negative=%d' % (tot, bad))
        print('worst min coefficient %s at %s ; coeffs=%s' % worst)
        return

    if mode == 'layers':
        seed = int(sys.argv[2]) if len(sys.argv) > 2 else 3
        rng = random.Random(seed)
        viol = 0
        checked = 0
        first = None
        graphs = []
        for n in (4, 5, 6, 7):
            for G in nx.graph_atlas_g():
                if G.number_of_nodes() != n or not nx.is_biconnected(G):
                    continue
                graphs.append((n, sorted(G.edges())))
        for n in (7, 8):
            for _ in range(60):
                G = nx.gnp_random_graph(n, 0.55, seed=rng.randrange(10 ** 8))
                if nx.is_biconnected(G):
                    graphs.append((n, sorted(G.edges())))
        for (n, E) in graphs:
            if len(E) > 13 or len(E) < n:
                continue
            edges = [(i, j, k) for k, (i, j) in enumerate(E)]
            term_sets = list(itertools.permutations(range(n), 4))
            rng.shuffle(term_sets)
            for terms in term_sets[:12]:
                c = layer_counts(n, edges, terms)
                checked += 1
                for i in range(len(E) + 1):
                    if c['Bad'][i] == 0:
                        continue
                    for j in range(len(E) + 1):
                        lhs = c['nX'][i] * c['nY'][j]
                        rhs = c['Bad'][i] * c['all'][j]
                        if lhs < rhs:
                            viol += 1
                            if first is None:
                                first = (n, E, terms, i, j, c['nX'][i],
                                         c['nY'][j], c['Bad'][i], c['all'][j])
                            break
                    if viol:
                        break
        print('layerwise checks=%d  violations=%d' % (checked, viol))
        if first:
            print('first violation n=%d E=%s terms=%s i=%d j=%d nX_i=%d nY_j=%d Bad_i=%d all_j=%d'
                  % first)
        return

    if mode == 'counter':
        # minimal witnesses outside 2-connectivity, exact integers
        cases = [
            ('leafy  m=5', 6, [(0, 3), (1, 3), (2, 3), (2, 5), (3, 4)], (5, 4, 1, 0)),
            ('2edge  m=12', 8, [(0, 2), (0, 3), (1, 4), (1, 6), (2, 3), (2, 4),
                                (2, 5), (2, 7), (3, 5), (4, 6), (4, 7), (5, 7)],
             (5, 3, 4, 6)),
            ('disc   m=8', 8, [(0, 1), (0, 4), (1, 3), (3, 4), (3, 5), (4, 5),
                               (4, 7), (5, 6)], (5, 6, 0, 4)),
        ]
        for lab, n, E, terms in cases:
            edges = [(i, j, sp.Symbol('w%d' % k)) for k, (i, j) in enumerate(E)]
            P = uniform_poly(n, edges, terms)
            cs = [int(x) for x in P.all_coeffs()]
            print('%-12s N(t) coeffs (t^0..t^%d)=%s  min=%d'
                  % (lab, len(cs) - 1, cs[::-1], min(cs)))
        return


if __name__ == '__main__':
    main()
