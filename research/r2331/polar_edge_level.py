# -*- coding: utf-8 -*-
"""DECISIVE: the deletion-contraction CROSS TERM
    polar(v(H-h), v(H/h)) = X0Y1 + X1Y0 - n0 Z1 - n1 Z0
on the EDGE-LEVEL multivariate ring (one variable per edge, exponents 0,1,2
encoded in base 3).  If every monomial coefficient is >= 0, then by
    Q(v0 + w_h v1) = Q(v0) + w_h polar(v0,v1) + w_h^2 Q(v1)
and induction on the number of U-edges, T_c is coefficientwise nonnegative
on ALL pure star graphs.  With R2331-A's reduction this closes K, hence (L).

Key mechanism: with per-edge variables, W_f = eps_f (g_f - 1) and
g_f gamma_f - eps_f >= 0 are monomial-wise identities; the uniform weight t
had collapsed different edge-supports into one degree and created fake
negative terms (the single root of all previous obstructions).
"""
import json
import os
import random
from collections import defaultdict

from edge_level_mtp import forest_classes, conv, add, sub


def contract_edges(edges, h, drop):
    """edges without index h, with endpoints of h identified."""
    u0, v0 = edges[h]
    lo, hi = min(u0, v0), max(u0, v0)
    out = []
    for i, (u, v) in enumerate(edges):
        if i == drop:
            continue
        u = lo if u == hi else u
        v = lo if v == hi else v
        out.append((u, v))
    return out


def class_polys(edges):
    pw = [3**i for i in range(len(edges))]
    n, a, b, c, e = forest_classes(edges)
    # forest_classes already uses base-3 codes over len(edges) edges
    Z = add(n, a, b, c, e)
    return (n, add(n, b, c), add(n, a, c), Z)


def cross(v0, v1):
    n0, X0, Y0, Z0 = v0
    n1, X1, Y1, Z1 = v1
    return sub(add(conv(X0, Y1), conv(X1, Y0)),
               add(conv(n0, Z1), conv(n1, Z0)))


def main():
    rng = random.Random(20261204)
    rep = {'checked': 0, 'all_nonnegative': 0, 'negative': []}
    for case in range(300):
        n = rng.randint(2, 5)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n)]
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        ne = rng.randint(1, min(5, len(poss)))
        U = rng.sample(poss, ne)
        edges = []
        for v in range(n):
            for term, k in enumerate(pure[v]):
                for _ in range(k):
                    edges.append((3+v, term))
        u_start = len(edges)
        for x, y in U:
            edges.append((3+x, 3+y))
        if len(edges) > 14:
            continue
        # choose a U-edge as the induction edge h
        h = u_start + rng.randrange(len(U))
        e0 = [e for i, e in enumerate(edges) if i != h]
        e1 = contract_edges(edges, h, h)
        assert len(e0) == len(e1) == len(edges)-1
        v0 = class_polys(e0)
        v1 = class_polys(e1)
        pol = cross(v0, v1)
        vals = [v for v in pol.values() if v != 0]
        rep['checked'] += 1
        if any(v < 0 for v in vals):
            rep['negative'].append({'case': case, 'pure': pure, 'U': U,
                                    'h': h, 'm': len(edges),
                                    'min': min(vals),
                                    'n_neg': sum(1 for v in vals if v < 0)})
            if len(rep['negative']) >= 5:
                break
        else:
            rep['all_nonnegative'] += 1
        if case % 75 == 0:
            print('case', case, 'ok', rep['all_nonnegative'], flush=True)
    rep['summary'] = {'checked': rep['checked'],
                      'cross_all_nonnegative': rep['all_nonnegative'],
                      'negative_cases': len(rep['negative'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'polar_edge_level.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['negative'][:3]:
        print('NEG', x, flush=True)


if __name__ == '__main__':
    main()
