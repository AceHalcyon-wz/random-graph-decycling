# -*- coding: utf-8 -*-
"""
R1341-Q -- full polynomial factor view of D_g for |M| = 2 examples.

Usage: python research/r1341q_full_factor.py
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
    f = sp.factor(Dg)
    print(f"=== {name}")
    print(f"  D_g = {f}")
    # also factor in d1 only (coefficients in d1):
    c = sp.Poly(Dg, d1)
    print("  d1-degree:", c.degree())
    for k in range(c.degree() + 1):
        ck = sp.factor(c.coeff_monomial(d1 ** k))
        print(f"    [d1^{k}] = {ck}")
    print()


def main():
    p, q, r, s, t = sp.symbols("p q r s t", positive=True)
    g, a, b, y1, y2 = 0, 1, 2, 3, 4

    show("isolated pair", 5, [(1, 2, p)], g, a, b, [y1, y2])
    H = [(a, y1, p), (y1, b, q), (b, y2, r), (y2, a, s)]
    show("C4", 5, H, g, a, b, [y1, y2])
    H = [(a, y1, p), (y1, b, q), (y1, y2, r)]
    show("A: a-y1-b + y1y2", 5, H, g, a, b, [y1, y2])
    H = [(a, y1, p), (y1, y2, q), (y2, b, r)]
    show("C: path a-y1-y2-b", 5, H, g, a, b, [y1, y2])
    H = [(y1, a, p), (y1, b, q), (y1, y2, r)]
    show("D: star", 5, H, g, a, b, [y1, y2])


if __name__ == "__main__":
    main()
