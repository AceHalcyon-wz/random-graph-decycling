# -*- coding: utf-8 -*-
"""
R1341-I -- symbolic factorisation probes for Omega on core-case graphs.

Omega(H;a,b,x) = II*(I+II+III+IV) + III*IV - I*V,  forest class sums of H on
the connectivity pattern of {a,b,x}.

Goal: identify a provable closed form for the core case (a,b,x in one
component).

Usage: python research/r1341i_omega_factor.py
"""
import sympy as sp


def Omega_sym(n, edges, a, b, x):
    m = len(edges)
    I = II = III = IV = V = sp.Integer(0)
    for mask in range(1 << m):
        par = list(range(n))
        ok = True
        w = sp.Integer(1)
        for i in range(m):
            if mask >> i & 1:
                u, v, wt = edges[i]
                ru, rv = u, v
                while par[ru] != ru:
                    ru = par[ru]
                while par[rv] != rv:
                    rv = par[rv]
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w = w * wt
        if not ok:
            continue

        def find(t):
            while par[t] != t:
                t = par[t]
            return t
        ca, cb, cx = find(a), find(b), find(x)
        ab, ax, bx = ca == cb, ca == cx, cb == cx
        if ab and ax:
            V += w
        elif ab:
            II += w
        elif ax:
            III += w
        elif bx:
            IV += w
        else:
            I += w
    Om = sp.expand(II * (I + II + III + IV) + III * IV - I * V)
    return Om, (I, II, III, IV, V)


def run(name, n, edges, a, b, x):
    Om, (I, II, III, IV, V) = Omega_sym(n, edges, a, b, x)
    print(f"--- {name}")
    print("  Omega =", sp.factor(Om))
    return Om


def main():
    # symbols
    p, q, r, s, t, u = sp.symbols("p q r s t u", positive=True)

    # T1: path a-x-b (x between a and b)
    run("path a-x-b", 3, [(0, 2, p), (2, 1, q)], 0, 1, 2)

    # T2: C4 a-x-b-c-a
    run("C4 a-x-b-c-a", 4, [(0, 2, p), (2, 1, q), (1, 3, r), (3, 0, s)], 0, 1, 2)

    # T3: P4  b-a-x-3   (the mismatch instance: a=0,b=2,x=1)
    run("P4 b-a-x-3", 4, [(0, 1, p), (0, 2, q), (1, 3, r)], 0, 2, 1)

    # T3b: same graph other marking: a=0,b=3,x=1  (a-x-c-b path with labels)
    run("P4 a-x-c-b", 4, [(0, 1, p), (1, 2, q), (2, 3, r)], 0, 3, 1)

    # T4: star x-{a,b,c} + edge a-b  (triangle a,x,b plus pendant x-c)
    run("tri(a,x,b)+pendant x-c", 4, [(0, 2, p), (2, 1, q), (2, 3, r), (0, 1, s)], 0, 1, 2)

    # T5: triangle a-x-c + edge c-b  (successful non-trivial case)
    run("tri(a,x,c)+edge c-b", 4, [(0, 2, p), (2, 3, q), (3, 0, r), (3, 1, s)], 0, 1, 2)

    # T6: K4 with labels a=0,b=1,x=2,g-side c=3 fully connected
    run("K4 (a,b,x,c all adjacent)", 4,
        [(0, 1, p), (0, 2, q), (0, 3, r), (1, 2, s), (1, 3, t), (2, 3, u)], 0, 1, 2)

    # T7: x connected to a,b and to a pendant y; plus b-c-a path? try: a-x-b plus x-y plus a-b
    run("tri(a,x,b)+pendant x-y", 5,
        [(0, 2, p), (2, 1, q), (0, 1, r), (2, 4, s)], 0, 1, 2)


if __name__ == "__main__":
    main()
