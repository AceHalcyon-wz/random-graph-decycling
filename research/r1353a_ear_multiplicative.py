# -*- coding: utf-8 -*-
"""
R1353-A -- ear extension of C11: multiplicativity probe.

Question: for N' = N + ear P (path p - x1 - ... - xm - q, all interior
vertices fresh, none carrying markers), does

   C11(N') =?  (Z_path(p!~q))^2 * C11(N)      [case p,q ordinary]

hold?  Analogous to the ear operator E = c I + lambda Split of R1222, the
hope is that the Split-part contributes zero to the C11 functional, making
the ear extension MULTIPLICATIVE (c^2 with c = (1+t)^m - t^m for weight-t
path; general weights: prod(1+w) - prod(w)).

Configurations:  base N = paw + markers 0,1,2,3 + g + edges gy1, gy2
(encoded as H-edges + ylist in Dg_poly), ear attached at various (p,q).

Probe: compare C11(N+P) with c^2 * C11(N) at random rational weights.

Usage: python research/r1353a_ear_multiplicative.py
"""
import sys
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def c11_eval(n, H, g, a, b, y1, y2, ws):
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    val = Fraction(0)
    for e, c in Dg.items():
        if e[mH] == 1 and e[mH + 1] == 1:
            t = Fraction(c)
            for i, ex in enumerate(e[:mH]):
                if ex:
                    t *= ws[i] ** ex
            val += t
    return val


def path_vals(ws):
    """Z_path(p!~q) and Z_path(p~q) for a path with edge weights ws."""
    import itertools
    c = Fraction(0)   # p!~q: any non-full subset sum
    full = Fraction(1)
    allw = Fraction(1)
    for w in ws:
        full *= (1 + w)
        allw *= w
    c = full - allw
    return c, allw


def main():
    rnd = random.Random(1353)
    # base N: paw edges (0,1),(1,2),(2,0),(2,3); markers a=0,b=1,y1=2,y2=3;
    # g = 4. Ear attached at p=2? no - avoid markers: p=3 (y2 is marker!)
    # take p=1? marker. Hmm every paw vertex is a marker except none free.
    # Use base with an extra free vertex 4: edges + (2,4). Ear at (4,4)? 
    # Simplest: ear attaches at two ORDINARY vertices. Add vertices 4,5
    # as pendant chain 3-4-5? but 3 = y2 marker. Let's make base:
    # edges (0,1),(1,2),(2,0),(2,3),(2,4),(4,5): free vertices 4,5.
    # Ear p=4,q=5 via fresh x=6: (4,6),(6,5).
    base_E = [(0, 1), (1, 2), (2, 0), (2, 3), (2, 4), (4, 5)]
    n = 8
    g, a, b, y1, y2 = 7, 0, 1, 2, 3   # g = 7 (free), markers 0,1,2,3
    ear_E = [(4, 6), (6, 5)]          # fresh interior vertex 6
    ok = True
    for trial in range(25):
        wb = [Fraction(rnd.randint(1, 9)) for _ in base_E]
        we = [Fraction(rnd.randint(1, 9)) for _ in ear_E]
        lhs = c11_eval(n, base_E + ear_E, g, a, b, y1, y2, wb + we)
        c, _ = path_vals(we)
        rhs = c * c * c11_eval(n, base_E, g, a, b, y1, y2, wb)
        if lhs != rhs:
            ok = False
            print("MISMATCH m=2:", trial, "lhs", lhs, "rhs", rhs,
                  "ratio", lhs / c / c if c else None)
    print("ear m=2 (interior fresh, p,q ordinary): C11 mult by c^2:", ok)

    # m=3 ear: (4,6),(6,8),(8,5)
    ear3 = [(4, 6), (6, 8), (8, 5)]
    n2 = 9
    ok3 = True
    for trial in range(25):
        wb = [Fraction(rnd.randint(1, 9)) for _ in base_E]
        we = [Fraction(rnd.randint(1, 9)) for _ in ear3]
        lhs = c11_eval(n2, base_E + ear3, g, a, b, y1, y2, wb + we)
        c, _ = path_vals(we)
        rhs = c * c * c11_eval(n2, base_E, g, a, b, y1, y2, wb)
        if lhs != rhs:
            ok3 = False
            print("MISMATCH m=3:", trial, "lhs", lhs, "rhs", rhs)
    print("ear m=3: C11 mult by c^2:", ok3)

    # m=1 ear = plain edge (4,5) - check too (should be different!)
    ear1 = [(4, 5)]  # parallel to existing edge (4,5)! use (4,6) new vertex
    # instead: treat m=1 as adding edge between 4 and 5 (parallel edge).
    ok1 = True
    for trial in range(25):
        wb = [Fraction(rnd.randint(1, 9)) for _ in base_E]
        we = [Fraction(rnd.randint(1, 9)) for _ in ear1]
        lhs = c11_eval(n, base_E + ear1, g, a, b, y1, y2, wb + we)
        c, _ = path_vals(we)
        rhs = c * c * c11_eval(n, base_E, g, a, b, y1, y2, wb)
        if lhs != rhs:
            ok1 = False
            print("MISMATCH m=1(parallel):", trial, "lhs", lhs, "rhs", rhs)
    print("ear m=1 (parallel edge): C11 mult by (1+w)^2? :", ok1)


if __name__ == "__main__":
    main()
