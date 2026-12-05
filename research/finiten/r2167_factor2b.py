# -*- coding: utf-8 -*-
"""R2167-A (v2): correct translation of the universal factor-2 Rayleigh bound.

Paper identity (Lemma 3.1):  Z_{G-e} Z_{G-f} - Z_G Z_H = z_e z_f R_ef,
with R_ef = (d_e Z)(d_f Z) - Z (d_e d_f Z), independent of z_e,z_f.
Universal relaxed inequality (Lorentzian / completely log-concave):
      Z_G * d_e d_f Z <= (2 - 2/m) * (d_e Z)(d_f Z),  m = |E(G)|,
at every positive weight vector.  At uniform weight t:
      d_e Z = A := Z_{u!~v}(G-e),  d_f Z = B := Z_{v!~w}(G-f),
      d_e d_f Z = C := Z_1(H),  H = G-{e,f}.
Test: (a) Z_G*C <= (2-2/m)*A*B; (b) derived bound
      T_c(H;t) >= -[(2-2/m)(1+t)^2 - 1] * Z_{u!~v}(H;t) * Z_{v!~w}(H;t).
"""
import sys, itertools, random
from fractions import Fraction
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


def ev(p, x):
    P = sp.Poly(sp.expand(p), t)
    s = Fraction(0)
    for c in P.all_coeffs():
        s = s * x + Fraction(int(c.p), int(c.q))
    return s


def main():
    rng = random.Random(20261120)
    tv = [Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4),
          Fraction(1), Fraction(2), Fraction(3), Fraction(10)]
    nA = 0; badA = []; nB = 0; badB = []; worst = Fraction(0); worstcase = None

    def run(n, E, tr, e, f, tag):
        nonlocal nA, nB, worst, worstcase
        u, v, w = tr
        G1 = [g for g in E if g != e]      # G - e
        G2 = [g for g in E if g != f]      # G - f
        H = [g for g in E if g != e and g != f]
        ZcG, CG = classes(n, E, u, v, w)
        Zc1, C1 = classes(n, G1, u, v, w)
        Zc2, C2 = classes(n, G2, u, v, w)
        ZcH, CH = classes(n, H, u, v, w)
        A = zp(C1['1'], t) + zp(C1['vw'], t) + zp(C1['uw'], t)
        B = zp(C2['1'], t) + zp(C2['uv'], t) + zp(C2['uw'], t)
        C = zp(CH['1'], t)
        ZG = sum(zp(CG[k], t) for k in CG)
        ZH = sum(zp(CH[k], t) for k in CH)
        nH_uv = zp(CH['1'], t) + zp(CH['vw'], t) + zp(CH['uw'], t)
        nH_vw = zp(CH['1'], t) + zp(CH['uv'], t) + zp(CH['uw'], t)
        a = zp(CH['uv'], t); b = zp(CH['vw'], t); c = zp(CH['uw'], t)
        nn = zp(CH['1'], t); ee = zp(CH['5'], t)
        Tc = sp.expand(a * b + a * c + b * c + c * c + c * nn - nn * ee)
        m = len(E)
        for x in tv:
            ZGx = ev(ZG, x); Ax = ev(A, x); Bx = ev(B, x); Cx = ev(C, x)
            nA += 1
            if ZGx * Cx > (2 - Fraction(2, m)) * Ax * Bx:
                badA.append((tag, n, E, tr, e, f, x, ZGx * Cx, (2 - Fraction(2, m)) * Ax * Bx))
            nx = ev(nH_uv, x) * ev(nH_vw, x)
            bound = -(2 - Fraction(2, m)) * (1 + x) ** 2 * nx + nx
            Tx = ev(Tc, x)
            nB += 1
            if Tx < bound:
                badB.append((tag, n, E, tr, e, f, x, Tx, bound))
            if nx > 0:
                r = (nx - Tx) / nx
                if r > worst:
                    worst = r; worstcase = (tag, n, E, tr, e, f, x)

    def scan(n, graphs, triples, tag, limit=None):
        cnt = 0
        for E in graphs:
            if not conn(n, E):
                continue
            for tr in triples(n):
                for e, f in itertools.combinations(E, 2):
                    if len(set(e) & set(f)) != 1:
                        continue
                    v = [x for x in e if x in f][0]
                    u = [x for x in e if x != v][0]
                    w = [x for x in f if x != v][0]
                    run(n, E, (u, v, w), e, f, tag)
                    cnt += 1
                    if limit and cnt > limit:
                        return

    scan(3, list(all_graphs(3)), lambda n: itertools.permutations(range(n), 3), 'K3')
    scan(4, list(all_graphs(4)), lambda n: itertools.permutations(range(n), 3), 'exh4')
    scan(5, list(all_graphs(5))[::6], lambda n: list(itertools.permutations(range(n), 3))[:12], 's5')
    named = {
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
    }
    for nm, (n, E) in named.items():
        for tr in list(itertools.permutations(range(n), 3))[:24]:
            for e, f in itertools.combinations(E, 2):
                if len(set(e) & set(f)) != 1:
                    continue
                v = [x for x in e if x in f][0]
                u = [x for x in e if x != v][0]
                w = [x for x in f if x != v][0]
                run(n, E, (u, v, w), e, f, nm)
    # random sparse
    for _ in range(40):
        n = rng.randint(6, 9)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(pairs)
        E = pairs[:rng.randint(n, min(len(pairs), 10))]
        if not conn(n, E):
            continue
        for tr in [tuple(rng.sample(range(n), 3)) for _ in range(3)]:
            for e, f in itertools.combinations(E, 2):
                if len(set(e) & set(f)) != 1:
                    continue
                v = [x for x in e if x in f][0]
                u = [x for x in e if x != v][0]
                w = [x for x in f if x != v][0]
                run(n, E, (u, v, w), e, f, 'rnd')
    print('A-tests', nA, 'violations', len(badA))
    print('B-tests', nB, 'violations', len(badB))
    print('max deficit ratio', float(worst), worstcase)
    for x in badA[:3]:
        print('A', x)
    for x in badB[:3]:
        print('B', x)


if __name__ == '__main__':
    main()
