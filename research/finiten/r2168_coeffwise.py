# -*- coding: utf-8 -*-
"""R2168-A: is the universal factor-2 Rayleigh bound COEFFICIENTWISE in t?

Test the polynomial inequality
      D := (2 - 2/m) * A * B - Z_G * C      (A=Z_{u!~v}(G-e), B=Z_{v!~w}(G-f), C=Z_1(H))
coefficientwise in t (uniform weight), plus the derived coefficientwise form
      D2 := (2 - 2/m)*(1+t)^2 * n1 * n2 - Z_H * Z_1,
where n1 = Z_{u!~v}(H), n2 = Z_{v!~w}(H).
If D (resp. D2) has a negative coefficient, record the smallest witness.
"""
import sys, itertools
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp

t = sp.symbols('t')


def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for msk in range(1 << len(pairs)):
        yield [pairs[i] for i in range(len(pairs)) if msk >> i & 1]


def conn(n, E):
    par = list(range(n))

    def fd(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for a, b in E:
        ra, rb = fd(a), fd(b)
        if ra != rb:
            par[ra] = rb
    return len({fd(i) for i in range(n)}) == 1


def coeffs(p):
    return sp.Poly(sp.expand(p), t).all_coeffs()[::-1]


def main():
    nD = 0; badD = []; nD2 = 0; badD2 = []

    def run(n, E, tr, e, f, tag):
        nonlocal nD, nD2
        u, v, w = tr
        H = [g for g in E if g != e and g != f]
        G1 = [g for g in E if g != e]
        G2 = [g for g in E if g != f]
        ZcG, CG = classes(n, E, u, v, w)
        Zc1, C1 = classes(n, G1, u, v, w)
        Zc2, C2 = classes(n, G2, u, v, w)
        ZcH, CH = classes(n, H, u, v, w)
        A = zp(C1['1'], t) + zp(C1['vw'], t) + zp(C1['uw'], t)
        B = zp(C2['1'], t) + zp(C2['uv'], t) + zp(C2['uw'], t)
        C = zp(CH['1'], t)
        ZG = sum(zp(CG[k], t) for k in CG)
        ZH = sum(zp(CH[k], t) for k in CH)
        n1 = zp(CH['1'], t) + zp(CH['vw'], t) + zp(CH['uw'], t)
        n2 = zp(CH['1'], t) + zp(CH['uv'], t) + zp(CH['uw'], t)
        m = len(E)
        D = sp.expand((2 - sp.Rational(2, m)) * A * B - ZG * C)
        D2 = sp.expand((2 - sp.Rational(2, m)) * (1 + t) ** 2 * n1 * n2 - ZH * C)
        nD += 1
        neg = [(i, c) for i, c in enumerate(coeffs(D)) if c < 0]
        if neg:
            badD.append((tag, n, E, tr, e, f, neg, str(sp.expand(D))))
        nD2 += 1
        neg2 = [(i, c) for i, c in enumerate(coeffs(D2)) if c < 0]
        if neg2:
            badD2.append((tag, n, E, tr, e, f, neg2, str(sp.expand(D2))))

    for n in (3, 4):
        for E in all_graphs(n):
            if not conn(n, E):
                continue
            for tr in itertools.permutations(range(n), 3):
                for e, f in itertools.combinations(E, 2):
                    if len(set(e) & set(f)) != 1:
                        continue
                    v = [x for x in e if x in f][0]
                    u = [x for x in e if x != v][0]
                    w = [x for x in f if x != v][0]
                    run(n, E, (u, v, w), e, f, 'exh%d' % n)
    named = {
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
        'theta223': (6, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 5), (5, 1)]),
    }
    for nm, (n, E) in named.items():
        for tr in list(itertools.permutations(range(n), 3))[:30]:
            for e, f in itertools.combinations(E, 2):
                if len(set(e) & set(f)) != 1:
                    continue
                v = [x for x in e if x in f][0]
                u = [x for x in e if x != v][0]
                w = [x for x in f if x != v][0]
                run(n, E, (u, v, w), e, f, nm)
    print('D tests', nD, 'coeffwise violations', len(badD))
    print('D2 tests', nD2, 'coeffwise violations', len(badD2))
    for x in badD[:3]:
        print('D-', x[0], x[1], x[2], x[3], x[4], x[5], 'neg', x[6])
    for x in badD2[:3]:
        print('D2-', x[0], x[1], x[2], x[3], x[4], x[5], 'neg', x[6])


if __name__ == '__main__':
    main()
