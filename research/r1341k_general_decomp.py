# -*- coding: utf-8 -*-
"""
R1341-K -- general decomposition test: is D_g a polynomial of TOTAL DEGREE <= 2
in the extra-edge weights {d_y = w(gy) : y in M}?

If moreover every coefficient is coefficientwise >= 0 (and mixed coefficients
C_{y y'} are given by a reduced object), the full Level-3 statement follows by
induction on the number of vertices:
    D_g = C_empty + sum_y d_y C_y + sum_{y<=y'} d_y d_y' C_{yy'}
with C_empty = Z Z^c >= 0, C_y = 2 Z II_y >= 0 (PROVED, |M|=1 case),
C_{yy} = Omega_y = D_y(H) >= 0 (by induction),
C_{yy'} = ??? (the remaining object).

Mode A: numeric H-weights, symbolic d_y -- test total degree in d.
Mode B: symbolic H-weights on a small graph -- test coefficientwise sign of
        the mixed coefficient C_{yy'} with |M|=2.

Usage: python research/r1341k_general_decomp.py A
       python research/r1341k_general_decomp.py B
"""
import sys
import itertools
import random

import sympy as sp


def D_g_sym(n, edges_g, g, a, b, d_syms):
    """edges_g: list of (u,v,w) for edges NOT incident to g (w = sympy expr).
    d_syms: dict y->symbol for the edges g-y.
    Returns D_g as sympy expression."""
    mH = len(edges_g)
    Mlist = sorted(d_syms)
    mG = len(Mlist)
    # full edge list: H edges + g-edges
    edges = list(edges_g) + [(g, y, d_syms[y]) for y in Mlist]
    m = mH + mG
    S = Ta = Tb = P = J = sp.Integer(0)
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
        cg, ca, cb = find(g), find(a), find(b)
        gab, gbb, abb = cg == ca, cg == cb, ca == cb
        if gab and gbb:
            J += w
        elif gab:
            Ta += w
        elif gbb:
            Tb += w
        elif abb:
            P += w
        else:
            S += w
    Z = S + Ta + Tb + P + J
    return sp.expand((S + P + Ta) * (S + P + Tb) - Z * S)


def mode_A(nH=5, seed=3):
    """H on vertices {a=1,b=2,c=3,...}, g=0, |M|=k.  Numeric H-weights."""
    rnd = random.Random(seed)
    g, a, b = 0, 1, 2
    Hs = [v for v in range(1, nH + 1)]  # H vertices
    allp = list(itertools.combinations(Hs, 2))
    # random H: pick a random subset of edges with random integer weights
    for trial in range(6):
        mH = rnd.randint(2, min(6, len(allp)))
        eset = rnd.sample(allp, mH)
        edges_g = [(u, v, sp.Integer(rnd.randint(1, 9))) for (u, v) in eset]
        k = rnd.randint(2, min(3, nH - 2))
        Mlist = rnd.sample([v for v in Hs if v not in (a, b)], k)
        dsyms = {y: sp.Symbol(f"d{y}", positive=True) for y in Mlist}
        Dg = D_g_sym(nH + 1, edges_g, g, a, b, dsyms)
        vars_ = list(dsyms.values())
        poly = sp.Poly(Dg, *vars_)
        deg = poly.total_degree()
        print(f"trial {trial}: H-edges={eset}, M={Mlist}, total degree in d = {deg}")
        if deg > 2:
            print("  !!! total degree > 2; monomials with deg>=3:")
            for mono, coeff in zip(poly.monoms(), poly.coeffs()):
                if sum(mono) >= 3:
                    print("   ", mono, coeff)
                    break


def mode_B(seed=5):
    """Small H with SYMBOLIC weights, |M|=2 -> coefficientwise sign of mixed C."""
    # H vertices: a=1,b=2,y=3,z=4 (n=5 incl g=0).  H edges: a-z, b-z, y-z
    # (so that y and z are both connected through z; a,b attached to z)
    p, q, r = sp.symbols("p q r", positive=True)
    d3, d4 = sp.symbols("d3 d4", positive=True)
    g, a, b = 0, 1, 2
    # H edges: (a,4),(b,4),(3,4): vertex 4 = z, 3 = y
    edges_g = [(1, 4, p), (2, 4, q), (3, 4, r)]
    dsyms = {3: d3, 4: d4}
    Dg = D_g_sym(5, edges_g, g, a, b, dsyms)
    Dg = sp.expand(Dg)
    print("D_g =", sp.factor(Dg))
    # mixed coefficient of d3*d4:
    mixed = sp.expand(sp.diff(Dg, d3, d4)).subs({d3: 0, d4: 0})
    print("mixed coeff C_{34} =", sp.expand(mixed))
    print("  factored:", sp.factor(mixed))
    # pure coefficients:
    c33 = sp.expand(Dg).coeff(d3, 2)
    c44 = sp.expand(Dg).coeff(d4, 2)
    print("C_33 =", sp.factor(c33))
    print("C_44 =", sp.factor(c44))
    # linear coefficients
    c3 = sp.expand(Dg).coeff(d3, 1).subs({d4: 0})
    c4 = sp.expand(Dg).coeff(d4, 1).subs({d3: 0})
    print("C_3 =", sp.factor(c3))
    print("C_4 =", sp.factor(c4))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "A"
    if mode == "A":
        mode_A()
    elif mode == "B":
        mode_B()
