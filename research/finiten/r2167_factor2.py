# -*- coding: utf-8 -*-
"""R2167-A gate: universal factor-2 Rayleigh bound for the forest polynomial.

Literature (arXiv:2610.00549 eq. in intro, citing Lorentzian / completely
log-concave polynomials):
      Z_G * d_e d_f Z_G  <=  (2 - 2/|E(G)|) * (d_e Z_G)(d_f Z_G)
at every positive weight vector; test at uniform weight lambda.

With G = H + {e,f}, e=uv, f=vw, and (d_e Z_G)(t) = Z_{u!~v}(H;t),
(d_f Z_G) = Z_{v!~w}(H;t), d_e d_f Z_G = Z_1(H;t), Z_G = Z_H + t Z_{u!~v}
+ t Z_{v!~w} + t^2 Z_1, this is equivalent to the derived one-sided bound

  T_c(H;t) >= -(1-2/m) * Z_{u!~v} Z_{v!~w} + t(Z_{u!~v}+Z_{v!~w}) Z_1 + t^2 Z_1^2.

Battery: exhaustive n<=4 + named graphs; several t values (exact rationals).
"""
import sys, itertools, random
from fractions import Fraction
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp, tc_from_classes

t = sp.symbols('t')


def connected(n, E):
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


def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    out = []
    for msk in range(1 << len(pairs)):
        E = [pairs[i] for i in range(len(pairs)) if msk >> i & 1]
        out.append(E)
    return out


def main():
    rng = random.Random(20261119)
    tests = 0; badA = []; badB = []; worst = Fraction(0)
    tv = [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(10)]

    def ev(p, x):
        P = sp.Poly(sp.expand(p), t)
        s = Fraction(0)
        for c in P.all_coeffs():
            s = s * x + Fraction(int(c.p), int(c.q))
        return s

    def run(Gn, GE, tr, e, f, tag):
        nonlocal tests, worst
        H = [g for g in GE if g != e and g != f]
        if not H:
            return
        Zc, C = classes(Gn, H, *tr)
        Zu = zp(C['uv'], t)    # placeholder; recompute proper below
        # proper: Z_{u!~v} = classes of H with u,v disconnected = n+b+c
        n = zp(C['1'], t); a = zp(C['uv'], t); b = zp(C['vw'], t); c = zp(C['uw'], t)
        ee = zp(C['5'], t)
        Zuv_n = n + b + c          # u not connected to v
        Zvw_n = n + a + c          # v not connected to w
        Z1 = n
        ZH = n + a + b + c + ee
        m = len(GE)
        for x in tv:
            ZG = ev(ZH, x) + x * ev(Zuv_n, x) + x * ev(Zvw_n, x) + x * x * ev(Z1, x)
            de = ev(Zuv_n, x); df = ev(Zvw_n, x); def_ = ev(Z1, x)
            lhs = ZG * def_
            rhs = (2 - Fraction(2, m)) * de * df
            if lhs > rhs:
                badA.append((tag, Gn, GE, tr, e, f, x, lhs, rhs))
            # derived bound
            Tc = ev(sp.expand(a * b + a * c + b * c + c * c + c * n - n * ee), x)
            bound = -(1 - Fraction(2, m)) * de * df + x * (de + df) * def_ + x * x * def_ * def_
            if Tc < bound:
                badB.append((tag, Gn, GE, tr, e, f, x, Tc, bound))
            tests += 1
            # deficit ratio: how much of the good product is needed
            if de * df > 0:
                r = (de * df - Tc) / (de * df)
                if r > worst:
                    worst = r

    for n in (3, 4):
        for E in all_graphs(n):
            if not connected(n, E):
                continue
            for tr in itertools.permutations(range(n), 3):
                for e, f in itertools.combinations(E, 2):
                    if len(set(e) & set(f)) != 1:
                        continue
                    v = [x for x in e if x in f][0]
                    u = [x for x in e if x != v][0]
                    w = [x for x in f if x != v][0]
                    if len({u, v, w}) < 3:
                        continue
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
        for tr in itertools.permutations(range(n), 3):
            for e, f in itertools.combinations(E, 2):
                if len(set(e) & set(f)) != 1:
                    continue
                v = [x for x in e if x in f][0]
                u = [x for x in e if x != v][0]
                w = [x for x in f if x != v][0]
                run(n, E, (u, v, w), e, f, nm)
    print('tests', tests)
    print('Rayleigh factor-2 violations:', len(badA))
    print('derived T_c lower-bound violations:', len(badB))
    print('max deficit ratio (good-coupling):', float(worst))
    for x in badA[:3]:
        print('A', x)
    for x in badB[:3]:
        print('B', x)


if __name__ == '__main__':
    main()
