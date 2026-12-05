# -*- coding: utf-8 -*-
"""R1817: ground truth at the diamond 2-sums -- the correct reading is the
parallel one (diamond contains xy, B contains xy, so G has a double edge xy).

Checks
------
(1) Delta(G) = b0^2 D_U + b1^2 D_V + b0 b1 X_UV  (R1795-A) on the diamond setups;
(2) R1804-A C-triple formula for every g whose contraction keeps x != y;
(3) for g = xy (contraction merges the terminals) the C-triple does not exist;
    both natural conventions are recorded together with the mismatch;
(4) t=1 independent brute force (plain integer counting, no sympy types).

usage: python research/r1817_normalform.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')
DIA = [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3)]      # diamond = K4 - (1,3)
K4 = [(0, 2), (0, 4), (0, 5), (2, 4), (2, 5), (4, 5)]
C4 = [(0, 2), (0, 4), (4, 5), (5, 2)]
E, F = (0, 1), (1, 2)
U, V, W = 0, 1, 2
DU = t * (3 * t + 1) * (3 * t ** 2 + 3 * t + 1)
DV = (2 * t + 1) ** 2
XU = (2 * t + 1) * (6 * t ** 2 + 4 * t + 1)


def remove_idx(Eedges, idxs):
    return [x for i, x in enumerate(Eedges) if i not in idxs]


def find_first(Eedges, e):
    return next(i for i, x in enumerate(Eedges) if x == e)


def Delta(n, Eedges, ie, jf, u, v, w):
    E0 = remove_idx(Eedges, {ie, jf})
    Z, nuv, nvw, sep = type_polys(n, E0, u, v, w)
    return sp.expand(nuv * nvw - Z * sep)


def H2(n, Eedges, ie, jf, E0, ig, u, v, w):
    F0 = remove_idx(E0, {ig})
    z, uu = type_polys(n, F0, u, v, w, extra=E0[ig])
    return sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])


def split(Eedges, x, y):
    b0 = b1 = sp.Integer(0)
    m = len(Eedges)
    for mask in range(1 << m):
        par = list(range(20))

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


def contract(Eedges, ie, u, v, w):
    a, b = sorted(Eedges[ie])
    mp = {i: (a if i == b else i) for i in range(20)}
    out = []
    for i, (p, q) in enumerate(Eedges):
        if i == ie:
            continue
        p2, q2 = mp[p], mp[q]
        if p2 != q2:
            out.append((min(p2, q2), max(p2, q2)))
    return out, mp[u], mp[v], mp[w], mp


def brute(n, Eedges, ie, jf, E0, ig, u, v, w):
    """plain integer counting at t=1 (independent of sympy types)."""
    def okforest(edges, sel):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        for i in sel:
            p, q = edges[i]
            rp, rq = find(p), find(q)
            if rp == rq:
                return None
            par[rp] = rq
        return find

    def zc(edges):
        m = len(edges)
        z = [0, 0, 0, 0]
        for mask in range(1 << m):
            sel = [i for i in range(m) if (mask >> i) & 1]
            fn = okforest(edges, sel)
            if fn is None:
                continue
            suv, svw, suw = fn(u) == fn(v), fn(v) == fn(w), fn(u) == fn(w)
            z[0] += 1
            z[1] += 1 if not suv else 0
            z[2] += 1 if not svw else 0
            z[3] += 1 if (not suv and not svw and not suw) else 0
        return z

    def uc(edges, g):
        m = len(edges)
        uu = [0, 0, 0, 0]
        for mask in range(1 << m):
            sel = [i for i in range(m) if (mask >> i) & 1]
            fn = okforest(edges, sel)
            if fn is None or fn(g[0]) == fn(g[1]):
                continue
            par = list(range(n))

            def find(a):
                while par[a] != a:
                    par[a] = par[par[a]]
                    a = par[a]
                return a

            for i in sel:
                p, q = edges[i]
                par[find(p)] = find(q)
            par[find(g[0])] = find(g[1])
            suv, svw, suw = find(u) == find(v), find(v) == find(w), find(u) == find(w)
            uu[0] += 1
            uu[1] += 1 if not suv else 0
            uu[2] += 1 if not svw else 0
            uu[3] += 1 if (not suv and not svw and not suw) else 0
        return uu

    F0 = remove_idx(E0, {ig})
    z = zc(F0)
    uu = uc(F0, E0[ig])
    return uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0]


def run(name, B):
    n = 6
    G = DIA + B
    ie = find_first(G, E)
    jf = find_first(G, F)
    dG = Delta(n, G, ie, jf, U, V, W)
    idxE0 = [i for i in range(len(G)) if i not in (ie, jf)]
    E0 = [G[i] for i in idxE0]
    b0, b1 = split(B, 0, 2)
    r1795 = sp.expand(dG - (b0 ** 2 * DU + b1 ** 2 * DV + b0 * b1 * XU)) == 0
    print('=== diamond + %s (|E|=%d, doubles of xy = %d) ===' % (name, len(G), G.count((0, 2))))
    print('  Delta(G) =', sp.factor(dG))
    print('  R1795-A Delta decomposition:', r1795)
    rows = []
    for ig, g in enumerate(E0):
        h = H2(n, G, ie, jf, E0, ig, U, V, W)
        hb = brute(n, G, ie, jf, E0, ig, U, V, W)
        Gc, u2, v2, w2, mp = contract(G, G.index(g) if G.count(g) == 1 else next(i for i, x in enumerate(G) if x == g and i not in (ie, jf)), U, V, W)
        # locate g's index in G (first occurrence outside e,f)
        gi = next(i for i, x in enumerate(G) if x == g and i not in (ie, jf))
        Gc, u2, v2, w2, mp = contract(G, gi, U, V, W)
        merged = (mp[0] == mp[2])
        rec = dict(g=list(g), merged=merged, H2=str(sp.factor(h)),
                   H2_t1=int(h.subs(t, 1)), brute_t1=hb,
                   brute_ok=(int(h.subs(t, 1)) == hb))
        if not merged:
            Bm = [x for i, x in enumerate(B) if x != g]
            b0p, b1p = split(Bm, 0, 2)
            a, bb = sorted(g)
            mpB = {i: (a if i == bb else i) for i in range(6)}
            Bc = []
            for (p, q) in Bm:
                p2, q2 = mpB[p], mpB[q]
                if p2 != q2:
                    Bc.append((min(p2, q2), max(p2, q2)))
            b0pp, b1pp = split(Bc, mpB[0], mpB[2])
            C = [sp.expand(b0 ** 2 - b0p ** 2 - t ** 2 * b0pp ** 2),
                 sp.expand(b1 ** 2 - b1p ** 2 - t ** 2 * b1pp ** 2),
                 sp.expand(b0 * b1 - b0p * b1p - t ** 2 * b0pp * b1pp)]
            pred = sp.expand((C[0] * DU + C[1] * DV + C[2] * XU) / t)
            rec.update(C=[str(sp.factor(x)) for x in C], match=sp.expand(pred - h) == 0)
            print('  g=%-7s H2=%-58s R1804-A match=%s  brute=%s' % (
                str(g), sp.factor(h), rec['match'], rec['brute_ok']))
        else:
            # Z(B/g): contract B and count forests (parallel edges kept)
            a, bb = sorted(g)
            mpB = {i: (a if i == bb else i) for i in range(6)}
            Bc = []
            for (p, q) in B:
                if (p, q) == sorted(g):
                    continue
                p2, q2 = mpB[p], mpB[q]
                if p2 != q2:
                    Bc.append((min(p2, q2), max(p2, q2)))
            Zbg = sp.expand(sum(split(Bc, 18, 19)))
            rec['Z_Bg'] = str(sp.factor(Zbg))
            print('  g=%-7s H2=%-58s [merged: no b\'\'; Z(B/g)=%s]  brute=%s' % (
                str(g), sp.factor(h), sp.factor(Zbg), rec['brute_ok']))
        rows.append(rec)
    return dict(name=name, r1795=r1795, Delta=str(sp.factor(dG)), rows=rows)


def main():
    out = [run('K4', K4), run('C4', C4)]
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1817_normalform.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(out, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
