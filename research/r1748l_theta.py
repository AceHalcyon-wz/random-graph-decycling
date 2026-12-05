# -*- coding: utf-8 -*-
"""R1748-L: systematic scan of the theta-graph family for the coefficient-wise
Kahn conjecture (R1748-A).

theta_{a,b,c}: two branch vertices s,t joined by three internally disjoint paths
of lengths a,b,c.  n = a+b+c-1, m = n+1.  We test three positions of the pair
(e,f): both first edges at s (adjacent at the branch), one edge on each of two
paths but deeper, and two consecutive edges on the same path.
"""
from __future__ import annotations
import json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1748_coeff_kahn import forests_poly_flags, polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def theta(a, b, c):
    """return (n, edges, path_edge_index_lists)"""
    edges = []
    paths = []
    nxt = 2
    s, t = 0, 1
    for L in (a, b, c):
        idx = []
        prev = s
        for _ in range(L - 1):
            edges.append((prev, nxt))
            idx.append(len(edges) - 1)
            prev = nxt
            nxt += 1
        edges.append((prev, t))
        idx.append(len(edges) - 1)
        paths.append(idx)
    return nxt, edges, paths


def delta_of(n, edges, e, f):
    z00, z10, z01, z11 = forests_poly_flags(n, edges, e, f)
    d = polymul(z10, z01)
    s = polymul(z00, z11)
    L = max(len(d), len(s))
    return [((d[i] if i < len(d) else 0) - (s[i] if i < len(s) else 0)) for i in range(L)]


def main():
    rep = dict(rows=[], bad=0)
    rows = rep['rows']
    for a in range(2, 6):
        for b in range(a, 6):
            for c in range(b, 6):
                n, es, paths = theta(a, b, c)
                if len(es) > 17:
                    continue
                cases = [('branch', paths[0][0], paths[1][0]),
                         ('deep', paths[0][0], paths[1][-1]),
                         ('same_path', paths[0][0], paths[0][1])]
                for (tag, e, f) in cases:
                    if e == f:
                        continue
                    d = delta_of(n, es, e, f)
                    mn = min(d)
                    rows.append(dict(a=a, b=b, c=c, n=n, m=len(es), tag=tag,
                                     e=e, f=f, min_coeff=mn, delta=d[:8]))
                    if mn < 0:
                        rep['bad'] += 1
                print('theta(%d,%d,%d) n=%-2d m=%-2d  mins=%s'
                      % (a, b, c, n, len(es),
                         [r['min_coeff'] for r in rows[-len(cases):]]), flush=True)
    print('\nrows=%d  counterexamples=%d' % (len(rows), rep['bad']))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1748l_theta.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
