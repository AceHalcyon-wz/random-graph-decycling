# -*- coding: utf-8 -*-
"""R2305: SEARCH for rational completing-square certificates of pairwise Kahn.

Exact identity (Cao arXiv:2610.36749v1 Section 4, transplanted here):

  Q_ef = N_e N_f - A N_ef
       = (N_e - theta A)(N_f - theta A) - A * P2,
  P2   = N_ef - theta (N_e + N_f) + theta^2 A.

Here A=Z_G(t)=sum_F t^{|F|}, N_e=sum_{F contains e} t^{|F|-1},
N_ef=sum_{F contains e,f} t^{|F|-2} (so Q_ef is the uniform-weight Rayleigh
difference).  If a rational theta makes P2 coefficientwise <= 0, then
Q_ef = (N_e-theta A)(N_f-theta A) + A*(-P2) is a VALUE-LEVEL proof of pairwise
negative correlation: the first term is >=0 for t>0 whenever N_e=N_f, and
A*(-P2) has nonnegative coefficients.  This is exactly Liu's
"R + sum of weighted squares / nonnegative kernels" certificate format.

We search theta over a rational grid on cycles, theta graphs and small
complete bipartite graphs, using exact integer/sympy arithmetic everywhere.
A hit is re-verified by exact coefficient comparison of the identity.

Output: research/cert/r2305_completing_square.json
"""
import json
import os
from fractions import Fraction
from itertools import combinations

import sympy as sp

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2302_theta_turan import build_theta

HERE = os.path.dirname(os.path.abspath(__file__))
t = sp.symbols("t", positive=True)


def four_polys(E, nv, e, f):
    masks = forest_masks(E, nv)
    A = [0] * (nv + 2)
    Ne = [0] * (nv + 2)
    Nf = [0] * (nv + 2)
    Nef = [0] * (nv + 2)
    for mask in masks:
        k = bin(mask).count("1")
        if k < len(A):
            A[k] += 1
        he = bool((mask >> e) & 1)
        hf = bool((mask >> f) & 1)
        if he and k - 1 >= 0 and k - 1 < len(A):
            Ne[k - 1] += 1
        if hf and k - 1 >= 0 and k - 1 < len(A):
            Nf[k - 1] += 1
        if he and hf and k - 2 >= 0 and k - 2 < len(A):
            Nef[k - 2] += 1
    return A, Ne, Nf, Nef


def p2_coeffs(A, Ne, Nf, Nef, theta):
    L = max(len(A), len(Ne), len(Nf), len(Nef))
    c = [0] * L
    for k, v in enumerate(Nef):
        c[k] += Fraction(v)
    for k, v in enumerate(Ne):
        c[k] -= theta * Fraction(v)
    for k, v in enumerate(Nf):
        c[k] -= theta * Fraction(v)
    for k, v in enumerate(A):
        c[k] += theta * theta * Fraction(v)
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def identity_ok(A, Ne, Nf, Nef, theta):
    """exact: Q = (Ne-th A)(Nf-th A) - A*P2"""
    L = max(len(A), len(Ne), len(Nf), len(Nef))
    p = sp.Poly(0, t)
    def poly(arr):
        return sp.Poly(sum(Fraction(v) * t ** k for k, v in enumerate(arr)), t)
    PA, PNe, PNf, PNef = poly(A), poly(Ne), poly(Nf), poly(Nef)
    rhs = sp.expand((PNe - theta * PA) * (PNf - theta * PA)
                    - PA * (PNef - theta * (PNe + PNf) + theta ** 2 * PA))
    lhs = sp.expand(PNe * PNf - PA * PNef)
    return sp.simplify(rhs - lhs) == 0


def search(name, E, nv, e, f):
    A, Ne, Nf, Nef = four_polys(E, nv, e, f)
    hits = []
    for den in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16):
        for num in range(-3 * den, 3 * den + 1):
            th = Fraction(num, den)
            c = p2_coeffs(A, Ne, Nf, Nef, th)
            if all(x <= 0 for x in c) and min(c) < 0:
                ok = identity_ok(A, Ne, Nf, Nef, sp.Rational(num, den))
                hits.append({"theta": str(th), "min_p2_coeff": str(min(c)),
                             "identity_exact": ok})
                if len(hits) >= 3:
                    return {"name": name, "e": e, "f": f, "m": len(E),
                            "hits": hits, "found": True}
    return {"name": name, "e": e, "f": f, "m": len(E),
            "hits": hits[:2], "found": False}


def kmn(m, n):
    E = [(i, m + j) for i in range(m) for j in range(n)]
    return E, m + n


def main():
    out = []
    for L in range(3, 9):
        E = [(i, (i + 1) % L) for i in range(L)]
        for (e, f) in [(0, 1), (0, L // 2)]:
            if e == f:
                continue
            r = search("C%d" % L, E, L, e, f)
            out.append(r)
            print(r["name"], e, f, "found", r["found"],
                  r["hits"][:1], flush=True)
    for lens in [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (1, 2, 3),
                 (2, 2, 3), (2, 3, 3), (3, 3, 3)]:
        E, nv = build_theta(lens)
        m = len(E)
        for (e, f) in [(0, 1), (0, m - 1)]:
            r = search("theta%s" % (lens,), E, nv, e, f)
            out.append(r)
            print(r["name"], e, f, "found", r["found"],
                  r["hits"][:1], flush=True)
    for m, n in [(2, 2), (2, 3), (3, 3), (2, 4), (3, 4)]:
        E, nv = kmn(m, n)
        r = search("K%d,%d" % (m, n), E, nv, 0, m * n - 1)
        out.append(r)
        print(r["name"], "found", r["found"], r["hits"][:1], flush=True)
    summary = {"cases": len(out),
               "cases_with_theta_witness": sum(1 for r in out if r["found"]),
               "all_hits_identity_exact": all(h["identity_exact"] for r in out
                                              for h in r["hits"])}
    p = os.path.join(HERE, "r2305_completing_square.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh,
                  ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
