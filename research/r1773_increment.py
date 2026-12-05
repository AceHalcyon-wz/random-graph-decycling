# -*- coding: utf-8 -*-
"""R1773: anatomy of the monotonicity increment Delta(G+g) - Delta(G).

For E0 = G - {e,f} and a new edge g, split the forests F of E0 by whether F+g
is still a forest and, if so, by its type X in {00,10,01,A}:

    z_X(G+g) = z_X(G) + t u_X(t),

so   Delta(G+g) - Delta(G) = t[ u10 z01 + u01 z10 - u00 zA - uA z00 ]
                            + t^2 [ u10 u01 - u00 uA ].

The script verifies this decomposition and tests the two halves
    (H1)  t^2 (u10 u01 - u00 uA)                >= 0   coefficientwise
    (H2)  t (u10 z01 + u01 z10 - u00 zA - uA z00) >= 0 coefficientwise
on random graphs.

usage: python research/r1773_increment.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1765_cycle_background import delta_poly  # noqa: E402

t = sp.symbols('t')


def type_polys(n, E0, u, v, w, extra=None):
    """z00,z10,z01,zA for forests of E0, and (if extra=g) the u-polynomials:
    forests F of E0 with F+g a forest, typed AFTER adding g."""
    z = [sp.Integer(0)] * 4
    uu = [sp.Integer(0)] * 4 if extra is not None else None
    m = len(E0)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k, ok = 0, True
        for i, (x, yy) in enumerate(E0):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(yy)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if not ok:
            continue
        suv = find(u) == find(v)
        svw = find(v) == find(w)
        suw = find(u) == find(w)
        z[0] += t ** k
        if not suv:
            z[1] += t ** k
        if not svw:
            z[2] += t ** k
        if not suv and not svw and not suw:
            z[3] += t ** k
        if extra is not None:
            rx, ry = find(extra[0]), find(extra[1])
            if rx != ry:
                par2 = par[:]
                par2[rx] = ry

                def find2(a):
                    while par2[a] != a:
                        par2[a] = par2[par2[a]]
                        a = par2[a]
                    return a

                suv2 = find2(u) == find2(v)
                svw2 = find2(v) == find2(w)
                suw2 = find2(u) == find2(w)
                uu[0] += t ** k
                if not suv2:
                    uu[1] += t ** k
                if not svw2:
                    uu[2] += t ** k
                if not suv2 and not svw2 and not suw2:
                    uu[3] += t ** k
    if extra is None:
        return z
    return z, uu


def coeffs(p, D):
    P = sp.Poly(sp.expand(p), t) if not sp.expand(p) == 0 else None
    return [(P.coeff_monomial(t ** k) if P is not None else 0) for k in range(D)]


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 21
    rng = random.Random(seed)
    rep = dict(identity_ok=0, identity_bad=0, h1_ok=0, h1_bad=0, h2_ok=0, h2_bad=0,
               fails=[])
    for _ in range(ntrials):
        n = rng.randint(4, 7)
        m = rng.randint(n - 1, min(2 * n, n * (n - 1) // 2))
        E = A.random_graph(n, m, rng)
        Es = {tuple(sorted(x)) for x in E}
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        if not pairs:
            continue
        e, f = rng.choice(pairs)
        o = A.orient(E, e, f)
        if o is None:
            continue
        u, v, w, _ = o
        E0 = [E[i] for i in range(len(E)) if i not in (e, f)]
        non = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in Es]
        if not non:
            continue
        g = rng.choice(non)
        z, uu = type_polys(n, E0, u, v, w, extra=g)
        z00, z10, z01, zA = z
        u00, u10, u01, uA = uu
        # identity check
        d_new = delta_poly(n, list(E) + [g], e, f)
        pred = sp.expand((z10 + t * u10) * (z01 + t * u01) - (z00 + t * u00) * (zA + t * uA))
        ident = sp.expand(d_new - pred) == 0
        rep['identity_ok' if ident else 'identity_bad'] += 1
        # H1: u10 u01 - u00 uA >= 0
        h1poly = sp.expand(u10 * u01 - u00 * uA)
        D1 = 40
        h1 = all(c >= 0 for c in coeffs(h1poly, D1))
        rep['h1_ok' if h1 else 'h1_bad'] += 1
        # H2: u10 z01 + u01 z10 - u00 zA - uA z00 >= 0
        h2poly = sp.expand(u10 * z01 + u01 * z10 - u00 * zA - uA * z00)
        h2 = all(c >= 0 for c in coeffs(h2poly, D1))
        rep['h2_ok' if h2 else 'h2_bad'] += 1
        if (not h1 or not h2) and len(rep['fails']) < 5:
            rep['fails'].append(dict(n=n, E=E, e=E[e], f=E[f], g=g,
                                     h1=h1, h2=h2))
    print('[INCREMENT] identity ok=%d bad=%d | H1 (u10u01>=u00uA): ok=%d bad=%d | H2: ok=%d bad=%d'
          % (rep['identity_ok'], rep['identity_bad'], rep['h1_ok'], rep['h1_bad'],
             rep['h2_ok'], rep['h2_bad']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1773_increment.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
