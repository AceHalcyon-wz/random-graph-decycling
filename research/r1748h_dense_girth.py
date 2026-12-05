# -*- coding: utf-8 -*-
"""R1748-H: counterexample hunt for the coefficient-wise Kahn conjecture on the
dangerous families (dense + large girth), with symmetry reduction.

The census of R1748-A capped at m <= 15.  Here we push to m = 21 but only on a
few representative edge pairs per graph (the graphs are edge-transitive or nearly
so, so one or two orbits suffice).  Focus:
  K7 (dense, m=21), Heawood (3-regular bipartite, girth 6, m=21),
  K44, K35 (bipartite dense-ish), diamond K4-e, K4-chain (2-cut gluing).
Report min coefficient of Delta; a negative one kills R1748-A.
"""
from __future__ import annotations
import json, os, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1748_coeff_kahn import forests_poly_flags, polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def delta_of(n, edges, e, f):
    z00, z10, z01, z11 = forests_poly_flags(n, edges, e, f)
    d = polymul(z10, z01)
    s = polymul(z00, z11)
    L = max(len(d), len(s))
    return [((d[i] if i < len(d) else 0) - (s[i] if i < len(s) else 0)) for i in range(L)]


def rep(name, n, edges, pairs, out):
    for (e, f) in pairs:
        t0 = time.time()
        d = delta_of(n, edges, e, f)
        mn = min(d)
        out.append(dict(graph=name, n=n, m=len(edges), e=e, f=f, min_coeff=mn,
                        delta_head=d[:6], delta_tail=d[-6:], secs=round(time.time() - t0, 1)))
        print('  %-12s n=%-2d m=%-2d pair=(%d,%d) min_coeff=%-4d  delta=%s%s  [%.1fs]'
              % (name, n, len(edges), e, f, mn, d[:5], '...' if len(d) > 8 else '',
                 time.time() - t0), flush=True)


def main():
    rep_out = dict(rows=[], bad=0)
    rows = rep_out['rows']

    K = lambda n: [(u, v) for u in range(n) for v in range(u + 1, n)]

    rep('K7', 7, K(7), [(0, 1), (0, 6)], rows)                      # m=21
    # Heawood graph: 14 vertices, 21 edges, girth 6, 3-regular, edge-transitive
    hea = []
    for i in range(7):
        hea.append((i, 7 + i))                 # spokes
        hea.append((i, 7 + (i + 1) % 7))       # one direction
        hea.append((i, 7 + (i + 3) % 7))       # chords -> girth 6
    hea = sorted({(min(a, b), max(a, b)) for (a, b) in hea})
    rep('Heawood', 14, hea, [(0, 7), (0, 8)], rows)                 # m=21
    # K44 : 16 edges
    k44 = [(u, 4 + v) for u in range(4) for v in range(4)]
    rep('K44', 8, k44, [(0, 4), (0, 5), (0, 9)], rows)              # adjacent / opposite
    # K35
    k35 = [(u, 3 + v) for u in range(3) for v in range(5)]
    rep('K35', 8, k35, [(0, 3), (0, 4)], rows)
    # diamond K4-e
    dia = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]
    rep('diamond', 4, dia, [(0, 1), (0, 3)], rows)
    # K4 chain of two blocks glued on an edge (2-cut gluing)
    # block1 = K4 on 0..3, block2 = K4 on 2..5, glued on edge (2,3)
    ch = sorted({(min(a, b), max(a, b)) for (a, b) in
                 (K(4) + [(u, v) for (u, v) in K(6) if u >= 2 and v >= 2 and (u, v) != (3, 2)])})
    rep('K4chain', 6, ch, [(0, 1), (2, 3)], rows)
    # K4 chain via explicit edge list (two K4's sharing the edge 2-3)
    ch2 = sorted({(min(a, b), max(a, b)) for (a, b) in
                  [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
                   (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)]})
    rep('K4chain2', 6, ch2, [(0, 1), (2, 3), (4, 5)], rows)

    rep_out['bad'] = sum(1 for r in rows if r['min_coeff'] < 0)
    print('\nrows=%d  counterexamples=%d' % (len(rows), rep_out['bad']))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1748h_dense_girth.json')
    json.dump(rep_out, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
