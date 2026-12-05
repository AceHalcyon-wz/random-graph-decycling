# -*- coding: utf-8 -*-
"""R1748-I: exact decomposition of Delta_ef by the {u,v,w} partition type.

For e = uv, f = vw and E0 = E\\{e,f}, classify each forest F of E0 by the
partition of {u,v,w} induced by F's components:
    A : u|v|w  (pairwise separated)        P0
    B : uv|w   (u~v, w out)                P1
    B': vw|u                               P2      (B' = B by u<->w symmetry)
    E : uw|v   (u~w, v out)                P3
    D : uvw    (all connected)             P4
Then z00 = A+2B+E+D, z10 = z01 = A+B+E, z11 = A (as polynomials in t), hence

    Delta_ef = (A+B+E)^2 - A(A+2B+E+D) = (B+E)^2 + A(E-D).

So coefficient-wise Kahn  <=>  (B+E)^2 >= A(D-E)  coefficient-wise.

This script gates the identity and measures the sign of D-E coefficient-wise
(if D <= E always, Delta >= 0 would follow at once -- so we test that first).
"""
from __future__ import annotations
import json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1748_coeff_kahn import forests_poly_flags, polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def types(n, edges, e, f):
    """return (A,B,Bp,E,D) as coefficient lists; e=uv, f=vw share v.

    A  : u|v|w      B : uv|w      Bp : vw|u      E : uw|v      D : uvw
    """
    u, v = edges[e]
    w = edges[f][0] if edges[f][1] == v else edges[f][1]
    rest = [i for i in range(len(edges)) if i not in (e, f)]
    m = len(rest)
    A = [0] * (m + 1); B = [0] * (m + 1); Bp = [0] * (m + 1)
    E = [0] * (m + 1); D = [0] * (m + 1)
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
                x1, y1 = edges[rest[b]]
                r1, r2 = find(x1), find(y1)
                if r1 == r2:
                    ok = False
                    break
                par[r1] = r2
                sz += 1
        if not ok:
            continue
        uv = find(u) == find(v)
        vw = find(v) == find(w)
        uw = find(u) == find(w)
        if not uv and not vw and not uw:
            A[sz] += 1
        elif uv and not vw and not uw:
            B[sz] += 1
        elif vw and not uv and not uw:
            Bp[sz] += 1
        elif uw and not uv and not vw:
            E[sz] += 1
        elif uv and vw and uw:
            D[sz] += 1
        else:
            raise RuntimeError('impossible type %s %s %s' % (uv, vw, uw))
    return A, B, Bp, E, D


def sub(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]


def add(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]


def main():
    rep = dict(rows=[], identity_ok=0, identity_bad=0)
    K = lambda n: [(i, j) for i in range(n) for j in range(i + 1, n)]
    cases = [
        ('K4', 4, K(4), [(0, 1, 2), (0, 1, 3)]),
        ('K5', 5, K(5), [(0, 1, 2), (0, 4, 3)]),
        ('K6m3', 6, K(6)[:12], [(0, 1, 2), (0, 1, 5)]),
        ('K33', 6, [(u, 3 + v) for u in range(3) for v in range(3)], [(0, 3, 4)]),
        ('C6', 6, [(i, (i + 1) % 6) for i in range(6)], [(0, 1, 2), (0, 1, 4)]),
        ('diamond', 4, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)], [(0, 1, 2)]),
        ('K35', 8, [(u, 3 + v) for u in range(3) for v in range(5)], [(0, 3, 4)]),
    ]
    for (name, n, es, triples) in cases:
        idx = {tuple(sorted(x)): i for i, x in enumerate(es)}
        for (a, b, c) in triples:
            # need edges e=(a,b), f=(b,c) to be adjacent at b
            key1 = tuple(sorted((a, b)))
            key2 = tuple(sorted((b, c)))
            if key1 not in idx or key2 not in idx:
                continue
            e, f = idx[key1], idx[key2]
            A, B, Bp, E, D = types(n, es, e, f)
            # gate: (A+B+E)(A+Bp+E) - A(A+B+Bp+E+D) == z10*z01 - z00*z11
            lhs = sub(polymul(add(A, add(B, E)), add(A, add(Bp, E))),
                      polymul(A, add(A, add(add(B, Bp), add(E, D)))))
            z00, z10, z01, z11 = forests_poly_flags(n, es, e, f)
            rhs = sub(polymul(z10, z01), polymul(z00, z11))
            L = max(len(lhs), len(rhs))
            lhs = lhs + [0] * (L - len(lhs))
            rhs = rhs + [0] * (L - len(rhs))
            ok = (lhs == rhs)
            rep['identity_ok' if ok else 'identity_bad'] += 1
            dme = sub(D, E)
            rep['rows'].append(dict(graph=name, e=e, f=f, ok=bool(ok), A=A, B=B, Bp=Bp,
                                    E=E, D=D, DminusE=dme, D_le_E=all(x <= 0 for x in dme)))
            print('  %-8s pair=(%d,%d) identity=%s  D=%s E=%s  D<=E? %s'
                  % (name, e, f, ok, D, E, all(x <= 0 for x in dme)), flush=True)
    print('\nidentity gate ok=%d bad=%d ; D<=E on %d/%d cases'
          % (rep['identity_ok'], rep['identity_bad'],
             sum(1 for r in rep['rows'] if r['D_le_E']), len(rep['rows'])))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1748i_type_decomp.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
