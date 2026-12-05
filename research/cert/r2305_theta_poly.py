# -*- coding: utf-8 -*-
"""R2305b: polynomial theta in the completing-square certificate.

r2305_completing_square.py showed: NO constant rational theta in [-3,3]
makes P2 = N_ef - theta(N_e+N_f) + theta^2 A coefficientwise <= 0 on 33
cases (cycles, thetas, K_{m,n}).  Here theta is allowed to be a LINEAR
polynomial theta(t) = alpha + beta t.  The identity

  Q_ef = (N_e - theta A)(N_f - theta A) - A P2

still holds for any theta (polynomial or not).  With N_e=N_f the first term is
a square => valuewise >=0; if P2 is coefficientwise <=0 and A coefficientwise
>=0, we get an explicit value-level Kahn certificate of exactly Liu's
"R + weighted squares" format.

All arithmetic is exact Fractions / sympy.  A hit is verified by exact
coefficient comparison of the identity.

Output: research/cert/r2305_theta_poly.json
"""
import json
import os
from fractions import Fraction
from itertools import product

import sympy as sp

from r2290_wagner_newton import forest_masks
from r2302_theta_turan import build_theta
from r2305_completing_square import four_polys, identity_ok

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def p2_coeffs_poly(A, Ne, Nf, Nef, alpha, beta):
    """theta = alpha + beta t; return coefficient list of P2 (exact)."""
    L = max(len(A), len(Ne), len(Nf), len(Nef)) + 3
    c = [Fraction(0)] * L
    for k, v in enumerate(Nef):
        c[k] += Fraction(v)
    for k, v in enumerate(Ne):
        c[k] -= alpha * Fraction(v)
        c[k + 1] -= beta * Fraction(v)
    for k, v in enumerate(Nf):
        c[k] -= alpha * Fraction(v)
        c[k + 1] -= beta * Fraction(v)
    # theta^2 * A = (alpha^2 + 2 alpha beta t + beta^2 t^2) A
    for k, v in enumerate(A):
        c[k] += alpha * alpha * Fraction(v)
        c[k + 1] += 2 * alpha * beta * Fraction(v)
        c[k + 2] += beta * beta * Fraction(v)
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def identity_poly(A, Ne, Nf, Nef, alpha, beta):
    def poly(arr):
        return sp.Poly(sum(Fraction(v) * t ** k for k, v in enumerate(arr)), t)
    PA, PNe, PNf, PNef = poly(A), poly(Ne), poly(Nf), poly(Nef)
    th = sp.Rational(alpha.numerator, alpha.denominator) \
        + sp.Rational(beta.numerator, beta.denominator) * t
    rhs = sp.expand((PNe - th * PA) * (PNf - th * PA)
                    - PA * (PNef - th * (PNe + PNf) + th ** 2 * PA))
    lhs = sp.expand(PNe * PNf - PA * PNef)
    return sp.simplify(rhs - lhs) == 0


def search(name, E, nv, e, f):
    A, Ne, Nf, Nef = four_polys(E, nv, e, f)
    grid = [Fraction(p, 4) for p in range(-8, 9)]
    hits = []
    for alpha, beta in product(grid, grid):
        c = p2_coeffs_poly(A, Ne, Nf, Nef, alpha, beta)
        if all(x <= 0 for x in c) and min(c) < 0:
            ok = identity_poly(A, Ne, Nf, Nef, alpha, beta)
            hits.append({"alpha": str(alpha), "beta": str(beta),
                         "min_p2_coeff": str(min(c)),
                         "p2_ncoeffs": len(c),
                         "identity_exact": ok})
            if len(hits) >= 3:
                break
        if len(hits) >= 3:
            break
    return {"name": name, "e": e, "f": f, "m": len(E),
            "Ne_equals_Nf": Ne == Nf,
            "found": len(hits) > 0, "hits": hits}


def kmn(m, n):
    E = [(i, m + j) for i in range(m) for j in range(n)]
    return E, m + n


def main():
    out = []
    for L in range(3, 9):
        E = [(i, (i + 1) % L) for i in range(L)]
        for e, f in [(0, 1), (0, L // 2)]:
            if e != f:
                out.append(search("C%d" % L, E, L, e, f))
    for lens in [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (2, 2, 3),
                 (3, 3, 3)]:
        E, nv = build_theta(lens)
        for e, f in [(0, 1), (0, len(E) - 1)]:
            out.append(search("theta%s" % (lens,), E, nv, e, f))
    for m, n in [(2, 2), (2, 3), (3, 3)]:
        E, nv = kmn(m, n)
        out.append(search("K%d,%d" % (m, n), E, nv, 0, m * n - 1))
    for r in out:
        print(r["name"], r["e"], r["f"], "Ne=Nf", r["Ne_equals_Nf"],
              "found", r["found"], r["hits"][:1], flush=True)
    summary = {"cases": len(out),
               "cases_with_polynomial_theta_witness":
                   sum(1 for r in out if r["found"]),
               "all_hits_identity_exact": all(h["identity_exact"] for r in out
                                              for h in r["hits"]),
               "constant_theta_no_go_cases": 33}
    p = os.path.join(HERE, "r2305_theta_poly.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh,
                  ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
