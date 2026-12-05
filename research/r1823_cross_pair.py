# -*- coding: utf-8 -*-
"""R1823: cross-pairing of the two halves X,Y of the complement form.

X = E_h(Z-D) + B B'_h - A D_h,   Y = E(Z_h-D_h) + B_h B' - A_h D,
(H2) = X + Y.  With e <-> f swapped (u <-> w) we get X', Y' and (H2) = X'+Y'.

Tested:
  (a) X+Y, X'+Y', X+Y', X'+Y   (coefficientwise, random graphs, clean g);
  (b) exhaustive n=5: every (G,e,f,g) with g clean, the integer values at t=1.

usage: python research/r1823_cross_pair.py
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def five(n, edges, u, v, w):
    c = [sp.Integer(0)] * 5
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k, ok = 0, True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                k += 1
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        uv, vw, uw = find(u) == find(v), find(v) == find(w), find(u) == find(w)
        if uv and vw:
            c[4] += t ** k
        elif uv:
            c[1] += t ** k
        elif vw:
            c[2] += t ** k
        elif uw:
            c[3] += t ** k
        else:
            c[0] += t ** k
    return [sp.expand(x) for x in c]


def five_int(n, edges, u, v, w):
    c = [0] * 5
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        ok = True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        uv, vw, uw = find(u) == find(v), find(v) == find(w), find(u) == find(w)
        if uv and vw:
            c[4] += 1
        elif uv:
            c[1] += 1
        elif vw:
            c[2] += 1
        elif uw:
            c[3] += 1
        else:
            c[0] += 1
    return c


def contract(E0, ig, n):
    a, b = sorted(E0[ig])
    mp = {i: (a if i == b else i) for i in range(n)}
    out = []
    for i, (p, q) in enumerate(E0):
        if i == ig:
            continue
        p2, q2 = mp[p], mp[q]
        if p2 != q2:
            out.append((min(p2, q2), max(p2, q2)))
    return out, mp


def half_polys(n, E, ie, jf, u, v, w):
    """list of (ig, X, Y) for every clean g."""
    E0 = [E[i] for i in range(len(E)) if i not in (ie, jf)]
    out = []
    for ig in range(len(E0)):
        if set(E0[ig]) & {u, v, w}:
            continue
        F0 = [x for i, x in enumerate(E0) if i != ig]
        A, B, Bp, Ee, Dd = five(n, F0, u, v, w)
        Z = sp.expand(A + B + Bp + Ee + Dd)
        Hc, mp = contract(E0, ig, n)
        Ah, Bh, Bph, Eh, Dh = five(n, Hc, mp[u], mp[v], mp[w])
        Zh = sp.expand(Ah + Bh + Bph + Eh + Dh)
        X = sp.expand(Eh * (Z - Dd) + B * Bph - A * Dh)
        Y = sp.expand(Ee * (Zh - Dh) + Bh * Bp - Ah * Dd)
        out.append((ig, X, Y))
    return E0, out


def nonneg(p):
    P = sp.Poly(sp.expand(p), t)
    return P.is_zero or all(c >= 0 for c in P.all_coeffs())


def main():
    rng = random.Random(13)
    cnt = dict(n=0, XY=0, XpYp=0, XYp=0, XpY=0)
    for trial in range(60):
        n = rng.randint(5, 7)
        allp = [(p, q) for p in range(n) for q in range(p + 1, n)]
        m = rng.randint(n, min(len(allp), 11))
        E = rng.sample(allp, m)
        cand = []
        for i, (a, b) in enumerate(E):
            for j, (c, d) in enumerate(E):
                if j == i:
                    continue
                if b == c and len({a, b, d}) == 3:
                    cand.append((i, j, a, b, d))
                if b == d and len({a, b, c}) == 3:
                    cand.append((i, j, a, b, c))
                if a == c and len({b, a, d}) == 3:
                    cand.append((i, j, b, a, d))
                if a == d and len({b, a, c}) == 3:
                    cand.append((i, j, b, a, c))
        if not cand:
            continue
        ie, jf, u, v, w = rng.choice(cand)
        E0a, L = half_polys(n, E, ie, jf, u, v, w)
        E0b, M = half_polys(n, E, jf, ie, w, v, u)
        if len(E0a) != len(E0b):
            continue
        for (ig, X, Y), (ig2, X2, Y2) in zip(L, M):
            if ig != ig2:
                continue
            cnt['n'] += 1
            cnt['XY'] += 1 if nonneg(sp.expand(X + Y)) else 0
            cnt['XpYp'] += 1 if nonneg(sp.expand(X2 + Y2)) else 0
            cnt['XYp'] += 1 if nonneg(sp.expand(X + Y2)) else 0
            cnt['XpY'] += 1 if nonneg(sp.expand(X2 + Y)) else 0
    print('[cross]', cnt)

    # exhaustive n = 5 at t = 1
    n = 5
    allp = [(p, q) for p in range(n) for q in range(p + 1, n)]
    tested = xneg = yneg = xyneg = 0
    for mask in range(1 << len(allp)):
        E = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(E) < 4:
            continue
        for ie in range(len(E)):
            for jf in range(len(E)):
                if ie == jf:
                    continue
                a, b = E[ie]
                c, d = E[jf]
                trip = None
                if b == c and len({a, b, d}) == 3:
                    trip = (a, b, d)
                elif b == d and len({a, b, c}) == 3:
                    trip = (a, b, c)
                elif a == c and len({b, a, d}) == 3:
                    trip = (b, a, d)
                elif a == d and len({b, a, c}) == 3:
                    trip = (b, a, c)
                if trip is None:
                    continue
                u, v, w = trip
                E0 = [E[i] for i in range(len(E)) if i not in (ie, jf)]
                for ig in range(len(E0)):
                    if set(E0[ig]) & {u, v, w}:
                        continue
                    tested += 1
                    F0 = [x for i, x in enumerate(E0) if i != ig]
                    A, B, Bp, Ee, Dd = five_int(n, F0, u, v, w)
                    Z = A + B + Bp + Ee + Dd
                    Hc, mp = contract(E0, ig, n)
                    Ah, Bh, Bph, Eh, Dh = five_int(n, Hc, mp[u], mp[v], mp[w])
                    Zh = Ah + Bh + Bph + Eh + Dh
                    X = Eh * (Z - Dd) + B * Bph - A * Dh
                    Y = Ee * (Zh - Dh) + Bh * Bp - Ah * Dd
                    xneg += 1 if X < 0 else 0
                    yneg += 1 if Y < 0 else 0
                    xyneg += 1 if X + Y < 0 else 0
    print('[n=5 exhaustive] tested=%d X(1)<0=%d Y(1)<0=%d (X+Y)(1)<0=%d' % (tested, xneg, yneg, xyneg))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1823_cross_pair.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(
        dict(cross=cnt, n5=dict(tested=tested, xneg=xneg, yneg=yneg, xyneg=xyneg)), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
