# -*- coding: utf-8 -*-
"""
R1352-B -- 1-cut (cut vertex) factorisation of C11 and cycle/wheel closed
forms.

(B1) N = N1 ∪ N2 sharing exactly one vertex c, markers and g-side in N1.
     Claim (R1206-A analogue):  C11(N) = Z(N2)^2 * C11(N1).
(B2) Print C11 for cycles C5/C6 and wheels W4/W5 (coefficient basis),
     look for closed positive forms (R-node base cases).

Usage: python research/r1352b_cutvertex.py
"""
import sys
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps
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


def forest_sum(n, E, ws):
    s = Fraction(0)
    for mask in forests(n, E):
        w = Fraction(1)
        for i in range(len(E)):
            if mask >> i & 1:
                w *= ws[i]
        s += w
    return s


def main():
    rnd = random.Random(1352)
    # --- B1: cut vertex c = 2 (shared), N2 = path 2-7-8 two edges
    N1E = [(0, 1), (1, 2), (2, 0), (2, 3)]
    N2E = [(2, 7), (7, 8)]
    Efull = N1E + N2E
    N = 9
    g, a, b, y1, y2 = 9 - 1, 0, 1, 2, 3   # g = 8? NO: g must be its own
    # vertex; use g = 6 (free), keep 7,8 for N2. Set g=6.
    g = 6
    ok = True
    for trial in range(30):
        w1 = [Fraction(rnd.randint(1, 9)) for _ in N1E]
        w2 = [Fraction(rnd.randint(1, 9)) for _ in N2E]
        lhs = c11_eval(N, Efull, g, a, b, y1, y2, w1 + w2)
        Z2 = forest_sum(N, N2E, w2)
        rhs = Z2 * Z2 * c11_eval(N, N1E, g, a, b, y1, y2, w1)
        if lhs != rhs:
            ok = False
            print("CUT MISMATCH:", trial, lhs, rhs)
    print("cut-vertex factorisation C11(N) = Z(N2)^2 C11(N1):", ok)

    # --- B2: cycles and wheels (sympy for closed form)
    import sympy as sp

    def sym_c11(n, H, g, a, b, y1, y2):
        Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
        ws = sp.symbols("w0:%d" % len(H))
        expr = 0
        for e, c in Dg.items():
            if e[mH] == 1 and e[mH + 1] == 1:
                t = c
                for i, ex in enumerate(e[:mH]):
                    if ex:
                        t *= ws[i] ** ex
                expr += t
        return sp.expand(expr)

    # C5: 0-1-2-3-4-0, markers a=0,b=1,y1=3,y2=4 (ab edge exists)
    E = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    e5 = sym_c11(6, E, 5, 0, 1, 3, 4)
    print("C5 factor:", sp.factor(e5))
    # W4: hub 0 + rim 1-2-3-4: markers a=1,b=2,y1=3,y2=4 (a-b is rim edge)
    E = [(0, 1), (0, 2), (0, 3), (0, 4),
         (1, 2), (2, 3), (3, 4), (4, 1)]
    w4 = sym_c11(6, E, 5, 1, 2, 3, 4)
    print("W4 factor:", sp.factor(w4))


if __name__ == "__main__":
    main()
