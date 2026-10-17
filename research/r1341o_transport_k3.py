# -*- coding: utf-8 -*-
"""
R1341-O -- test the TRANSPORT duality (K-3):

    C_{2 e_y} := (1/2) d^2 D_g / d d_y^2
              == D_y( H^[y] ),   H^[y] := H + { y y' : y' in M \\ {y} }

(the edges g-y' are transported to y-y'; edge g-y is dropped).

Verified by hand on two examples (C4, isolated-pair).  Now symbolic machine
check on a family of graphs.

Usage: python research/r1341o_transport_k3.py
"""
import sys
import sympy as sp

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341k_general_decomp import D_g_sym


def check(name, n, H_edges, g, a, b, y1, y2):
    d1, d2 = sp.symbols("d1 d2", positive=True)
    # left: second derivative of D_g in d1
    Dg = sp.expand(D_g_sym(n, H_edges, g, a, b, {y1: d1, y2: d2}))
    C2 = sp.expand(sp.diff(Dg, d1, 2)) / 2
    # right: D_{y1} on H^[y1]: H edges + (y1,y2) [weight d2'; y1's own H-edges
    # stay as H edges]
    Ht = list(H_edges) + [(y1, y2, d2)]
    # y1's incident edges within H (to a,b and others) must be passed as dmap? No:
    # D_{y1} treats y1 as the shared vertex; all its incident edges are its
    # "ghost+extra" edges.  Separate H_edges into those NOT incident to y1 and
    # the rest.
    rest = [(u, v, w) for (u, v, w) in Ht if u != y1 and v != y1]
    inc = [(u, v, w) for (u, v, w) in Ht if u == y1 or v == y1]
    dmap = {}
    for (u, v, w) in inc:
        other = v if u == y1 else u
        dmap[other] = dmap.get(other, 0) + w   # parallel edges merge by weight sum
    Dy1 = sp.expand(D_g_sym(n, rest, y1, a, b, dmap))
    diff = sp.factor(sp.expand(C2 - Dy1))
    ok = (diff == 0)
    print(f"{name}: {'OK' if ok else 'DIFF = ' + str(diff)}")
    return ok


def main():
    p, q, r, s, t = sp.symbols("p q r s t", positive=True)
    g, a, b, y1, y2 = 0, 1, 2, 3, 4
    d2s = sp.Symbol("d2", positive=True)

    # isolated pair (hand-checked)
    check("isolated y1,y2", 5, [(1, 2, p)], g, a, b, y1, y2)

    # C4 (hand-checked)
    H = [(a, y1, p), (y1, b, q), (b, y2, r), (y2, a, s)]
    check("C4 a-y1-b-y2-a", 5, H, g, a, b, y1, y2)

    # case A: a-y1-b + y1-y2  (y2 attached to y1)
    H = [(a, y1, p), (y1, b, q), (y1, y2, r)]
    check("A: a-y1-b + y1y2", 5, H, g, a, b, y1, y2)

    # case B: tri(a,y1,y2)+y1-b
    H = [(a, y1, p), (a, y2, q), (y1, y2, r), (y1, b, s)]
    check("B: tri(a,y1,y2)+y1b", 5, H, g, a, b, y1, y2)

    # case C: path a-y1-y2-b
    H = [(a, y1, p), (y1, y2, q), (y2, b, r)]
    check("C: path a-y1-y2-b", 5, H, g, a, b, y1, y2)

    # case D: star y1-(a,b,y2)
    H = [(y1, a, p), (y1, b, q), (y1, y2, r)]
    check("D: star", 5, H, g, a, b, y1, y2)

    # K4-ish: a,b,y1,y2 all in K4 (all pairs)
    H = [(a, y1, p), (a, y2, q), (y1, y2, r), (y1, b, s), (y2, b, t),
         (a, b, sp.Symbol("u6", positive=True))]
    check("K4 all", 5, H, g, a, b, y1, y2)

    # a single H-edge a-y1 only
    check("single edge a-y1", 5, [(a, y1, p)], g, a, b, y1, y2)


if __name__ == "__main__":
    main()
