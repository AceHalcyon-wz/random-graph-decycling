# -*- coding: utf-8 -*-
"""
R1347-B -- fit of the second shell c_{2n-5} against the electrical pool.

Collect for a set of connected N configurations:
  y  = c_{2n-5}/tau^2   (second shell, normalised)
  x1 = TI^2             (= c_{2n-4}/tau^2)
  x2 = R1+R2,   x3 = R1*R2,   x4 = sum_h u1(h)u2(h),
  x5 = sum_h u1(h)^2,   x6 = sum_h u2(h)^2,
where R1 = R(g,a), R2 = R(g,b), u_i(h) = h_e(e_i, h).

Solve exact rational least-fit / check for small-integer relations.

Usage: python research/r1347b_fit.py
"""
import sys
import itertools
import random
import numpy as np
import sympy as sp
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341k_general_decomp import D_g_sym


def collect(n, H_edges, extra, g, a, b):
    t = sp.Symbol("t", positive=True)
    ds = {y: t for y in extra}
    Dg = sp.expand(D_g_sym(n, [(u, v, t) for (u, v) in H_edges], g, a, b, ds))
    poly = sp.Poly(Dg, t)
    deg = poly.degree()
    c5 = poly.coeff_monomial(t ** (deg - 1))
    Nedges = list(H_edges) + [(g, y) for y in extra]
    L = np.zeros((n, n))
    for (u, v) in Nedges:
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    Lp = np.linalg.pinv(L)
    w = np.linalg.eigvalsh(L)
    nz = w[np.abs(w) > 1e-9]
    tau = float(np.prod(nz) / n)

    def bv(u, v):
        bb = np.zeros(n)
        bb[u] = 1
        bb[v] = -1
        return bb
    b1, b2 = bv(g, a), bv(g, b)
    TI = b1 @ Lp @ b2
    R1 = b1 @ Lp @ b1
    R2 = b2 @ Lp @ b2
    s12 = sum((b1 @ Lp @ bv(u, v)) * (b2 @ Lp @ bv(u, v)) for (u, v) in Nedges)
    s11 = sum((b1 @ Lp @ bv(u, v)) ** 2 for (u, v) in Nedges)
    s22 = sum((b2 @ Lp @ bv(u, v)) ** 2 for (u, v) in Nedges)
    return float(c5), tau, TI, R1, R2, s12, s11, s22, deg


def main():
    cases = [
        ("C4", 5, [(1, 3), (3, 2), (2, 4), (4, 1)], [3, 4], 0, 1, 2),
        ("K4e", 5, [(1, 3), (3, 2), (2, 4), (4, 1), (1, 2)], [3, 4], 0, 1, 2),
        ("A", 5, [(1, 3), (2, 3), (3, 4)], [3, 4], 0, 1, 2),
        ("D", 5, [(3, 1), (3, 2), (3, 4)], [3, 4], 0, 1, 2),
        ("tri+pend", 5, [(1, 3), (3, 2), (3, 4), (1, 2)], [3, 4], 0, 1, 2),
        ("C5", 6, [(1, 3), (3, 2), (2, 4), (4, 5), (5, 1)], [3, 4], 0, 1, 2),
    ]
    print(f"{'name':10s} {'c5':>6s} {'tau':>6s} {'c5/tau2':>10s} {'TI2':>10s} "
          f"{'R1+R2':>8s} {'R1R2':>8s} {'s12':>8s} {'s11':>8s} {'s22':>8s}")
    for (name, n, H, extra, g, a, b) in cases:
        c5, tau, TI, R1, R2, s12, s11, s22, deg = collect(n, H, extra, g, a, b)
        print(f"{name:10s} {c5:6.1f} {tau:6.2f} {c5/tau**2:10.5f} {TI**2:10.5f} "
              f"{R1+R2:8.4f} {R1*R2:8.4f} {s12:8.4f} {s11:8.4f} {s22:8.4f}")


if __name__ == "__main__":
    main()
