# -*- coding: utf-8 -*-
"""R1820: scope test of R1804-A -- the C-triple formula needs x != y in B/g.

R1804-A:  (H2)*t = C0*D_U + C1*D_V + C2*X_UV,
   C0 = b0^2-b0'^2-t^2 b0''^2, C1 = b1^2-b1'^2-t^2 b1''^2, C2 = b0b1-b0'b1'-t^2 b0''b1'',
where b'',b''' are the x~y splits of B/g.

When g=xy the contraction identifies x and y and no such split exists.  We test
the two natural conventions (b0''=Z(B/g),b1''=0) vs (b0''=0,b1''=Z(B/g)) and
compare with the direct (H2) for the diamond + B 2-sums.

usage: python research/r1820_r1804_scope.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')
DIAMOND = [(0, 1), (1, 2), (0, 3), (2, 3)]
E, F = (0, 1), (1, 2)
U, V, W = 0, 1, 2
# R1805-A A-side triple for the diamond
DU = t * (3 * t + 1) * (3 * t ** 2 + 3 * t + 1)
DV = (2 * t + 1) ** 2
XU = (2 * t + 1) * (6 * t ** 2 + 4 * t + 1)


def forest_split(n, Eedges, x, y):
    b0 = b1 = sp.Integer(0)
    m = len(Eedges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k, ok = 0, True
        for i, (p, q) in enumerate(Eedges):
            if (mask >> i) & 1:
                k += 1
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        if find(x) == find(y):
            b1 += t ** k
        else:
            b0 += t ** k
    return sp.expand(b0), sp.expand(b1)


def Ztotal(n, Eedges):
    return forest_split(n + 2, [(x, y) for (x, y) in Eedges], n, n + 1)[0]


def H2direct(n, G, e, f, g, u, v, w):
    E0 = [x for i, x in enumerate(G) if x != e and x != f and x != g]
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    return sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])


def contract(n, Eedges, g):
    a, b = sorted(g)
    mp = {i: (a if i == b else i) for i in range(n)}
    out = []
    for (p, q) in Eedges:
        p2, q2 = mp[p], mp[q]
        if p2 == q2:
            continue
        out.append((min(p2, q2), max(p2, q2)))
    return out, mp


def run(name, B):
    n = 6
    G = DIAMOND + B
    b0, b1 = forest_split(n, B, 0, 2)
    rows = []
    for g in B:
        Bm = [x for x in B if x != g]
        b0p, b1p = forest_split(n, Bm, 0, 2)
        Bc, mp = contract(n, Bm, g)
        merged = (mp[0] == mp[2])
        H2 = H2direct(n, G, E, F, g, U, V, W)
        rec = dict(g=list(g), merged=merged, H2=str(sp.factor(H2)))
        if not merged:
            b0pp, b1pp = forest_split(n, Bc, mp[0], mp[2])
            C0 = sp.expand(b0 ** 2 - b0p ** 2 - t ** 2 * b0pp ** 2)
            C1 = sp.expand(b1 ** 2 - b1p ** 2 - t ** 2 * b1pp ** 2)
            C2 = sp.expand(b0 * b1 - b0p * b1p - t ** 2 * b0pp * b1pp)
            pred = sp.expand((C0 * DU + C1 * DV + C2 * XU) / t)
            rec.update(C=[str(sp.factor(x)) for x in (C0, C1, C2)],
                       pred=str(sp.factor(pred)),
                       match=sp.expand(pred - H2) == 0)
        else:
            Zbg = Ztotal(n, Bc)
            for tag, bpp in (('Z,0', (Zbg, sp.Integer(0))),
                             ('0,Z', (sp.Integer(0), Zbg))):
                b0pp, b1pp = bpp
                C0 = sp.expand(b0 ** 2 - b0p ** 2 - t ** 2 * b0pp ** 2)
                C1 = sp.expand(b1 ** 2 - b1p ** 2 - t ** 2 * b1pp ** 2)
                C2 = sp.expand(b0 * b1 - b0p * b1p - t ** 2 * b0pp * b1pp)
                pred = sp.expand((C0 * DU + C1 * DV + C2 * XU) / t)
                rec['conv_' + tag] = dict(C=[str(sp.factor(x)) for x in (C0, C1, C2)],
                                          pred=str(sp.factor(pred)),
                                          match=sp.expand(pred - H2) == 0,
                                          diff=str(sp.expand(pred - H2)))
        rows.append(rec)
        print('  g=%-7s merged=%-5s H2=%s' % (str(g), merged, sp.factor(H2)))
        if not merged:
            print('      R1804-A match =', rec['match'], ' C0 =', rec['C'][0])
        else:
            for tag in ('Z,0', '0,Z'):
                print('      conv %-3s match=%s diff=%s' % (tag, rec['conv_' + tag]['match'],
                                                            rec['conv_' + tag]['diff']))
    return dict(name=name, b=(str(b0), str(b1)), rows=rows)


def main():
    K4 = [(0, 2), (0, 4), (0, 5), (2, 4), (2, 5), (4, 5)]
    C4 = [(0, 2), (0, 4), (4, 5), (5, 2)]
    out = [run('K4', K4), run('C4', C4)]
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1820_r1804_scope.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(out, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
