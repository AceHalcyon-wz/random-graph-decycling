# -*- coding: utf-8 -*-
"""
R1341-P -- test the TRANSPORT formulas for the LINEAR coefficient (K-5):

    c1^{(y)} := d D_g / d d_y |_{d_y=0}
             ?=  2 * Z(H^[y]) * II_y(H^[y])

where H^[y] := H + { y y' : y' in M \\ {y} }  (transported graph),
II_y = forest sum of H^[y] with a~b and y separated from both,
Z    = total forest sum of H^[y].

Together with K-3 (C_{2 e_y} = D_y(H^[y])) this would give, by
  * inner induction on |M| (c0 = D on the graph with gy deleted), and
  * outer induction on |V| (c2 = D_y(H^[y]), |V(H^[y])| = n - 1),
  * coefficientwise non-negativity of c1 = 2 Z * II_y,
a complete proof of per-edge monotonicity and hence of Level-3.

Usage: python research/r1341p_transport_k5.py
"""
import sys
import sympy as sp

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341k_general_decomp import D_g_sym
from r1341b_level3_lowerbound import build


def Z_II(n, edges, y, a, b, symlist):
    """edges: list of (u,v) (no weights); symlist: sympy symbol per edge.
    Returns (Z, II_y) as sympy expressions."""
    out = build(n, edges, y, a, b)   # [S, Ta, Tb, P, J, Z]
    S, Ta, Tb, P, J, Z = out

    def evaldict(D):
        s = sp.Integer(0)
        for e, c in D.items():
            t = sp.Integer(c)
            for i, ex in enumerate(e):
                if ex:
                    t = t * symlist[i] ** ex
            s += t
        return s
    return evaldict(Z), evaldict(P)


def check(name, n, H_edges, g, a, b, y1, y2):
    d1, d2 = sp.symbols("d1 d2", positive=True)
    Dg = sp.expand(D_g_sym(n, H_edges, g, a, b, {y1: d1, y2: d2}))
    c1 = sp.expand(sp.diff(Dg, d1)).subs({d1: 0})
    # RHS: transported graph H^[y1] = H + (y1,y2) [weight d2]; y1 as shared vertex
    Ht = [(y1, y2)] + [(u, v) for (u, v, w) in H_edges]
    syms = [d2] + [w for (u, v, w) in H_edges]
    Zt, IIt = Z_II(n, Ht, y1, a, b, syms)
    rhs = 2 * Zt * IIt
    diff = sp.factor(sp.expand(c1 - rhs))
    ok = (diff == 0)
    print(f"{name}: {'OK' if ok else 'DIFF = ' + str(diff)}")
    return ok


def main():
    p, q, r, s, t = sp.symbols("p q r s t", positive=True)
    g, a, b, y1, y2 = 0, 1, 2, 3, 4

    check("isolated y1,y2", 5, [(1, 2, p)], g, a, b, y1, y2)
    H = [(a, y1, p), (y1, b, q), (b, y2, r), (y2, a, s)]
    check("C4 a-y1-b-y2-a", 5, H, g, a, b, y1, y2)
    H = [(a, y1, p), (y1, b, q), (y1, y2, r)]
    check("A: a-y1-b + y1y2", 5, H, g, a, b, y1, y2)
    H = [(a, y1, p), (a, y2, q), (y1, y2, r), (y1, b, s)]
    check("B: tri(a,y1,y2)+y1b", 5, H, g, a, b, y1, y2)
    H = [(a, y1, p), (y1, y2, q), (y2, b, r)]
    check("C: path a-y1-y2-b", 5, H, g, a, b, y1, y2)
    H = [(y1, a, p), (y1, b, q), (y1, y2, r)]
    check("D: star", 5, H, g, a, b, y1, y2)
    H = [(a, y1, p), (a, y2, q), (y1, y2, r), (y1, b, s), (y2, b, t),
         (a, b, sp.Symbol("u6", positive=True))]
    check("K4 all", 5, H, g, a, b, y1, y2)
    check("single edge a-y1", 5, [(a, y1, p)], g, a, b, y1, y2)


if __name__ == "__main__":
    main()
