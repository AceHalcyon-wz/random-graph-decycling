# -*- coding: utf-8 -*-
"""R1717-E: extended gate for the exact Sigma identity.

(1) larger n (8,9) and dense range m up to 2n-4;
(2) weighted form: for arbitrary positive rational weights w_{xy} on non-edges,
        Sigma_w = sum_{xy notin E} w_{xy} [S(U+xy) - S(U)]
    equals the identity with N -> W, N_A -> W_A, Q -> weighted Q.
"""
from __future__ import annotations

import os
import random
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, eta_of  # noqa: E402
from r1717_sigma import (part_of, typ, nonedges, S_of,  # noqa: E402
                         S_, T1_, T2_, P_, I_)


def Sigma_w_direct(n, edges, tri, w):
    S0 = S_of(n, edges, tri)
    return sum(w[e] * (S_of(n, edges + [e], tri) - S0) for e in nonedges(n, edges))


def Sigma_w_identity(n, edges, tri, w):
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    NE = nonedges(n, edges)
    g, a, b = tri
    W = sum(w[e] for e in NE)
    tot = Fraction(0)
    for (ka, kb), wt in res['dist'].items():
        pa = part_of(ka, n)
        pb = part_of(kb, n)
        ta = typ(pa, tri)
        tb = typ(pb, tri)
        eta = eta_of(ta, tb)
        WA = sum(w[e] for e in NE if pa[e[0]] != pa[e[1]])
        WB = sum(w[e] for e in NE if pb[e[0]] != pb[e[1]])

        def Q(P, u, v):
            if P[u] == P[v]:
                return Fraction(0)
            return sum(w[e] for e in NE if {P[e[0]], P[e[1]]} == {P[u], P[v]})

        def MB(P):
            if len({P[g], P[a], P[b]}) != 2:
                return Fraction(0)
            return max(Q(P, g, a), Q(P, g, b), Q(P, a, b))

        s = eta * (WA + WB - W)
        if ta == S_:
            Qga, Qgb, Qab = Q(pa, g, a), Q(pa, g, b), Q(pa, a, b)
            if tb == I_:
                s -= Qga + Qgb + Qab
            elif tb == T2_:
                s -= Qga + Qab
            else:
                s -= Qab
        elif ta == T1_:
            if tb == T2_:
                s += Q(pa, g, b)
        elif ta == P_:
            if tb != I_:
                s += Q(pa, a, g)
        if ta == S_:
            s += MB(pb)
        elif ta == T1_:
            if tb == T2_:
                s += MB(pb)
            elif tb == S_:
                s -= Q(pb, g, b)
        elif ta == P_:
            s += MB(pb)
        tot += wt * s
    return tot


def main():
    random.seed(31)
    bad = 0
    tot = 0
    for _ in range(60):
        n = random.choice([8, 9])
        tri = tuple(random.sample(range(n), 3))
        m = random.randint(2 * n - 8, 2 * n - 4)
        edges = []
        for _ in range(m):
            u = random.randrange(n)
            v = random.randrange(n)
            while v == u:
                v = random.randrange(n)
            edges.append((u, v))
        NE = nonedges(n, edges)
        w = {e: Fraction(random.randint(1, 9), random.randint(1, 5)) for e in NE}
        a1 = Sigma_w_direct(n, edges, tri, w)
        a2 = Sigma_w_identity(n, edges, tri, w)
        tot += 1
        if a1 != a2:
            bad += 1
            if bad <= 5:
                print("MISMATCH n=%d m=%d tri=%s direct=%s ident=%s" % (n, m, tri, a1, a2))
    print("weighted/dense gate: bad=%d / %d" % (bad, tot))


if __name__ == '__main__':
    main()
