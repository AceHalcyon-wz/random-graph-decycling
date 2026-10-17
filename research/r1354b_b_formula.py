# -*- coding: utf-8 -*-
"""
R1354-B -- explicit formula for B and its two-layer anatomy.

Class-level linear response: for each class polynomial C in {A1, A2, Z, S}
of the graph N, C(N+e) = C + w * C1, where C1 collects forests with e.
Hence (two-line algebra):
  D_g(N+e) = D_g(N) + w*B_D + w^2*D_g(N/e),
  B_D = A1_1*A2 + A1*A2_1 - Z_1*S - Z*S_1.
Extracting the d1d2-key commutes with adding e (e not a star edge), so
  B = [d1d2] B_D = 2[d1d2](A1_1 A2) - 2[d1d2](Z_1 S)    (a<->b symmetric).

Verify this identity against the engine, and report the coefficientwise
signs of both terms.

Usage: python research/r1354b_b_formula.py
"""
import sys
import itertools
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly


def poly_dict(n, edges, keep_fn):
    """dict polynomial over `edges` monomials where keep_fn(mask) true."""
    out = {}
    for mask in forests(n, edges):
        if keep_fn(mask):
            e = monom(len(edges), mask)
            out[e] = out.get(e, 0) + 1
    return out


def classes_with_edge(n, edges, w_index, g, a, b):
    """class polys restricted to forests containing w_index; e dropped
    from the monomial exponents."""
    A1 = {}
    A2 = {}
    Z = {}
    S = {}
    for mask in forests(n, edges):
        if not (mask >> w_index & 1):
            continue
        find = comps(n, edges, mask)
        cg, ca, cb = find(g), find(a), find(b)
        gab = cg == ca
        gbb = cg == cb
        abb = ca == cb
        e = list(monom(len(edges), mask))
        e[w_index] -= 1          # drop the edge e exponent
        e = tuple(e)
        # A1 = "g!~a" class? NO: A1^{y} uses centre y; here D_g classes
        # use centre g: A1 = S+P+Tb ("g!~a"), A2 = S+P+Ta ("g!~b"),
        # Z = all, S = "g|a|b".
        if gab and gbb:
            Z[e] = Z.get(e, 0) + 1
        elif gab:
            Z[e] = Z.get(e, 0) + 1
            A2[e] = A2.get(e, 0) + 1     # g~a class contributes to A2
        elif gbb:
            Z[e] = Z.get(e, 0) + 1
            A1[e] = A1.get(e, 0) + 1     # g~b class contributes to A1
        elif abb:
            Z[e] = Z.get(e, 0) + 1
            A1[e] = A1.get(e, 0) + 1
            A2[e] = A2.get(e, 0) + 1
        else:
            Z[e] = Z.get(e, 0) + 1
            A1[e] = A1.get(e, 0) + 1
            A2[e] = A2.get(e, 0) + 1
            S[e] = S.get(e, 0) + 1
    return A1, A2, Z, S


def main():
    # configuration: base with an addable internal edge e
    cases = [
        # (n, H, e, g, a, b, y1, y2)
        (8, [(0, 1), (1, 2), (2, 0), (2, 3), (2, 4), (2, 5)],
         (4, 5), 7, 0, 1, 2, 3),
        (6, [(0, 1), (1, 2), (2, 3), (3, 4), (2, 4)], (3, 4), 5, 0, 1, 2, 4),
        (6, [(0, 1), (1, 2), (2, 3), (3, 0)], (1, 3), 5, 0, 1, 2, 3),
    ]
    for (n, H, e, g, a, b, y1, y2) in cases:
        H_e = H + [e]
        idx_e = len(H)
        # engine B = [w_e] key(1,1) of D_g(N+e)
        Dg, mH = Dg_poly(n, H_e, g, a, b, [y1, y2])
        B_eng = {}
        for ee, c in Dg.items():
            if ee[mH] == 1 and ee[mH + 1] == 1 and ee[idx_e] == 1:
                key = tuple(x for i, x in enumerate(ee[:mH])
                            if i != idx_e)
                B_eng[key] = B_eng.get(key, 0) + c
        B_eng = {k: v for k, v in B_eng.items() if v != 0}
        # full polys of N
        def full(n, edges, centre_g, aa, bb):
            A1 = {}
            A2 = {}
            Z = {}
            S = {}
            for mask in forests(n, edges):
                find = comps(n, edges, mask)
                cg, ca, cb = find(centre_g), find(aa), find(bb)
                gab, gbb, abb = cg == ca, cg == cb, ca == cb
                e_ = monom(len(edges), mask)
                Z[e_] = Z.get(e_, 0) + 1
                if gab and gbb:
                    pass
                elif gab:
                    A2[e_] = A2.get(e_, 0) + 1
                elif gbb:
                    A1[e_] = A1.get(e_, 0) + 1
                elif abb:
                    A1[e_] = A1.get(e_, 0) + 1
                    A2[e_] = A2.get(e_, 0) + 1
                else:
                    A1[e_] = A1.get(e_, 0) + 1
                    A2[e_] = A2.get(e_, 0) + 1
                    S[e_] = S.get(e_, 0) + 1
            return A1, A2, Z, S
        A1, A2, Z, S = full(n, H, g, a, b)
        A1_1, A2_1, Z_1, S_1 = classes_with_edge(n, H_e, idx_e, g, a, b)

        def mul(P, Q):
            R = {}
            for e1, c1 in P.items():
                for e2, c2 in Q.items():
                    e = tuple(a_ + b_ for a_, b_ in zip(e1, e2))
                    R[e] = R.get(e, 0) + c1 * c2
            return {k: v for k, v in R.items() if v != 0}

        def sub(P, Q):
            R = dict(P)
            for e, c in Q.items():
                R[e] = R.get(e, 0) - c
            return {k: v for k, v in R.items() if v != 0}

        T1 = mul(A1_1, A2)
        T2 = mul(Z_1, S)
        B_pred = sub({k: 2 * v for k, v in T1.items()},
                     {k: 2 * v for k, v in T2.items()})
        same = (B_pred == B_eng)
        n1 = sum(1 for v in T1.values() if v < 0)
        n2 = sum(1 for v in T2.values() if v < 0)
        print(f"case e={e}: B formula match: {same}")
        print(f"   [d1d2](A1_1 A2) negs: {n1};"
              f" [d1d2](Z_1 S) negs: {n2};"
              f" |B| keys: {len(B_eng)}")


if __name__ == "__main__":
    main()
