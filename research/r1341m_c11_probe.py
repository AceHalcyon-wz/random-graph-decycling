# -*- coding: utf-8 -*-
"""
R1341-M -- extract the six coefficient polynomials of D_g in (d1, d2) for
representative graphs, to identify the structure of the mixed term C_{11}.

Usage: python research/r1341m_c11_probe.py
"""
import sys
import sympy as sp

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341k_general_decomp import D_g_sym


def show(name, n, H_edges, g, a, b, ys):
    p, q, r, s, t, u6 = sp.symbols("p q r s t u6", positive=True)
    d1, d2 = sp.symbols("d1 d2", positive=True)
    dsyms = {ys[0]: d1, ys[1]: d2}
    Dg = sp.expand(D_g_sym(n, H_edges, g, a, b, dsyms))
    print(f"=== {name}")
    C = {}
    for i in range(3):
        for j in range(3):
            c = sp.expand(sp.diff(Dg, d1, i, d2, j)).subs({d1: 0, d2: 0}) / (
                sp.factorial(i) * sp.factorial(j))
            C[(i, j)] = sp.expand(c)
    for key in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]:
        print(f"  C{key} = {sp.factor(C[key])}")
    print()


def main():
    p, q, r, s, t = sp.symbols("p q r s t", positive=True)
    # labels: g=0, a=1, b=2, y1=3, y2=4, extra=5
    g, a, b, y1, y2 = 0, 1, 2, 3, 4

    # (A) H: path a - y1 - b, leaf y2 on y1
    H = [(a, y1, p), (y1, b, q), (y1, y2, r)]
    show("A: a-y1-b + y1-y2", 5, H, g, a, b, [y1, y2])

    # (B) H: triangle a,y1,y2 + b hanging off y1
    H = [(a, y1, p), (a, y2, q), (y1, y2, r), (y1, b, s)]
    show("B: tri(a,y1,y2) + y1-b", 5, H, g, a, b, [y1, y2])

    # (C) H: path a - y1 - y2 - b
    H = [(a, y1, p), (y1, y2, q), (y2, b, r)]
    show("C: path a-y1-y2-b", 5, H, g, a, b, [y1, y2])

    # (D) H: star y1: a,b,y2 all attached to y1
    H = [(y1, a, p), (y1, b, q), (y1, y2, r)]
    show("D: star y1 -(a,b,y2)", 5, H, g, a, b, [y1, y2])

    # (E) H: cycle a-y1-b-y2-a (C4)
    H = [(a, y1, p), (y1, b, q), (b, y2, r), (y2, a, s)]
    show("E: C4 a-y1-b-y2-a", 5, H, g, a, b, [y1, y2])


if __name__ == "__main__":
    main()
