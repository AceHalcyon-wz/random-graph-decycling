# -*- coding: utf-8 -*-
"""R2166-A gate: cut-vertex factorisation of T_c.

If v is a cut vertex of H and all of u,v,w lie in one part (1-sum H = G1 *_v G2,
terminals in G1), then  Z_P(H) = Z_P(G1)*Z(G2) for all five classes, hence
T_c(H) = Z(G2)^2 * T_c(G1)  (Q homogeneous of degree 2).
If instead v separates u and w, R2150-A gives T_c(H) = 0.
Both are tested here on random 1-sums (also with a cut vertex that does NOT
separate u,w but has all terminals in one part).
"""
import sys, random, itertools
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp, tc_from_classes
from r2164_dccross import vec, Q, nonneg

t = sp.symbols('t')


def ztot(n, E):
    m = len(E)
    cnt = [0] * (m + 1)
    for msk in range(1 << m):
        par = list(range(n))

        def f(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        ok = True
        for i in range(m):
            if msk >> i & 1:
                a, b = E[i]
                ra, rb = f(a), f(b)
                if ra != rb:
                    par[ra] = rb
                else:
                    ok = False
                    break
        if ok:
            cnt[bin(msk).count('1')] += 1
    return sum(c * t ** i for i, c in enumerate(cnt))


def join_at_v(n1, E1, n2, E2):
    """1-sum at vertex v=0 of both graphs. Returns (n, E, v)."""
    E = list(E1)
    for (a, b) in E2:
        a2 = a if a != 0 else 0
        b2 = b if b != 0 else 0
        E.append((a2 + (0 if a2 == 0 else n1 - 1), b2 + (0 if b2 == 0 else n1 - 1)))
    return n1 + n2 - 1, E


def main():
    rng = random.Random(20261117)
    ok = 0; bad = 0; zero_ok = 0; zero_bad = 0
    for trial in range(120):
        n1 = rng.randint(4, 6)
        pairs1 = [(i, j) for i in range(n1) for j in range(i + 1, n1)]
        rng.shuffle(pairs1)
        E1 = pairs1[:rng.randint(n1 - 1, min(len(pairs1), n1 + 2))]
        # make G1 connected on all its vertices (so terminals in one part)
        # include star edges 0-i to guarantee connectivity at 0
        E1 = list(E1) + [(0, i) for i in range(1, n1)]
        n2 = rng.randint(2, 5)
        pairs2 = [(i, j) for i in range(n2) for j in range(i + 1, n2)]
        rng.shuffle(pairs2)
        E2 = [(0, i) for i in range(1, n2)] + pairs2[:rng.randint(0, min(len(pairs2), 2))]
        n, E = join_at_v(n1, E1, n2, E2)
        # terminals u,v,w all in G1 (0..n1-1), v is the cut vertex 0
        cand = [i for i in range(1, n1)]
        rng.shuffle(cand)
        u, w = cand[0], cand[1]
        tr = (u, 0, w)
        # T_c(H)
        Zc, C = classes(n, E, *tr)
        TcH = tc_from_classes(C, t)
        # factorisation: T_c(G1)*Z(G2)^2
        Z1c, C1 = classes(n1, E1, *tr)
        Tc1 = tc_from_classes(C1, t)
        Zg2 = ztot(n2, E2)
        pred = sp.expand(Tc1 * Zg2 ** 2)
        if sp.expand(TcH - pred) == 0:
            ok += 1
        else:
            bad += 1
            if bad <= 3:
                print('FACT BAD', n1, E1, n2, E2, tr, sp.expand(TcH - pred))
        # separated case: u in G1-side, w in G2-side (labelled w' in G2)
        if n2 >= 2:
            w2 = 1 + (n1 - 1)   # vertex 1 of G2 relabelled
            trs = (u, 0, w2)
            Zc2, C2 = classes(n, E, *trs)
            Tcs = tc_from_classes(C2, t)
            if sp.expand(Tcs) == 0:
                zero_ok += 1
            else:
                zero_bad += 1
                if zero_bad <= 3:
                    print('ZERO BAD', n1, E1, n2, E2, trs, Tcs)
    print('factorisation ok/bad:', ok, bad)
    print('zero(same? separated) ok/bad:', zero_ok, zero_bad)


if __name__ == '__main__':
    main()
