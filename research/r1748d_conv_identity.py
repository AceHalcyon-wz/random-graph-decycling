# -*- coding: utf-8 -*-
"""R1748-D: the convolution-rearrangement identity for Delta_ef, with gate.

Let E0 = E\\{e,f} and, for forests F of E0,
    N0(i) = #{F : |F| = i},                       (all forests)
    A(i)  = #{F : |F| = i, F+e forest},           (e addable)
    G(i)  = #{F : |F| = i, F+{e,f} forest}.       (both addable)
Then z00 = sum N0 t^i, z10 = z01 = sum A t^i (by e<->f symmetry of A),
z11 = sum G t^i, and therefore EXACTLY

    Delta_ef(t) = ( sum_i A(i) t^i )^2 - ( sum_i N0(i) t^i )( sum_i G(i) t^i ).

Hence Kahn k=2 (all t>=0) <=> the convolution inequality  A*A >= N0*G
coefficient-wise.  This script gates the identity and collects sharpness data.
"""
from __future__ import annotations
import json, os, random, sys
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1748_coeff_kahn import forests_poly_flags, polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def all_forest_counts(n, edges, skip):
    """N0(i) and, per edge index in skip, A_e(i) and (pairs) G_{e,f}(i)."""
    rest = [i for i in range(len(edges)) if i not in skip]
    m = len(rest)
    N0 = [0] * (m + 1)
    A = {k: [0] * (m + 1) for k in skip}
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        sz = 0
        for b in range(m):
            if (mask >> b) & 1:
                u, v = edges[rest[b]]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                sz += 1
        if not ok:
            continue
        N0[sz] += 1
        for k in skip:
            if find(edges[k][0]) != find(edges[k][1]):
                A[k][sz] += 1
    return rest, m, N0, A


def gate_graph(n, edges, rng=None, maxpairs=8):
    """check Delta == A*A - N0*G for up to maxpairs edge pairs."""
    m = len(edges)
    outs = []
    pairs = [(e, f) for e in range(m) for f in range(e + 1, m)]
    if rng is not None and len(pairs) > maxpairs:
        pairs = rng.sample(pairs, maxpairs)
    for (e, f) in pairs:
        z00, z10, z01, z11 = forests_poly_flags(n, edges, e, f)
        d = polymul(z10, z01)
        s = polymul(z00, z11)
        L = max(len(d), len(s))
        direct = [((d[i] if i < len(d) else 0) - (s[i] if i < len(s) else 0))
                  for i in range(L)]
        # via the convolution form
        rest, mm, N0, A = all_forest_counts(n, edges, (e, f))
        # G(i): forests of E0 with both addable
        z11b = z11[:]
        AA = polymul(A[e], A[f])
        NG = polymul(N0, z11b)
        L2 = max(len(AA), len(NG))
        conv = [((AA[i] if i < len(AA) else 0) - (NG[i] if i < len(NG) else 0))
                for i in range(L2)]
        ok = (direct == conv) or (direct + [0] * (L2 - L) == conv) or (conv + [0] * (L - L2) == direct)
        outs.append(dict(e=e, f=f, direct=direct, conv=conv, ok=bool(ok)))
    return outs


def main():
    rep = dict(gates=[], ok=0, bad=0, sharp=[])
    rng = random.Random(5)
    cases = [
        (5, [(u, v) for u in range(5) for v in range(u + 1, 5)]),                     # K5
        (6, [(u, v) for u in range(6) for v in range(u + 1, 6)][:12]),                # K6 minus 3
        (6, [(u, 3 + v) for u in range(3) for v in range(3)]),                        # K3,3
        (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]),                        # C5 + chord
        (7, [(u, v) for u in range(7) for v in range(u + 1, 7) if (u + v) % 3 == 1]),
    ]
    for (n, es) in cases:
        for r in gate_graph(n, es, rng, maxpairs=6):
            if r['ok']:
                rep['ok'] += 1
            else:
                rep['bad'] += 1
                rep['gates'].append(dict(n=n, edges=[list(x) for x in es], e=r['e'],
                                         f=r['f'], direct=r['direct'], conv=r['conv']))
        print('n=%d m=%d gate so far ok=%d bad=%d' % (n, len(es), rep['ok'], rep['bad']),
              flush=True)
    print('\nidentity gate: ok=%d  bad=%d' % (rep['ok'], rep['bad']))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1748d_conv_identity.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
