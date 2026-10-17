# -*- coding: utf-8 -*-
"""
R1353-B -- edge-addition three-term recursion for C11.

Probe:  C11(N + e) =?  C11(N) + w*B + w^2 * C11(N/e)
where N/e is the contraction (e between ordinary vertices).  Then
coefficient-nonnegativity of C11 propagates across edge additions iff
B is coefficientwise >= 0 in the other edge weights.

Both are probed numerically (exact integer polynomials).

Usage: python research/r1353b_edge_three.py
"""
import sys
import itertools
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def c11_poly_dict(n, H, g, a, b, y1, y2):
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    out = {}
    for e, c in Dg.items():
        if e[mH] == 1 and e[mH + 1] == 1:
            key = e[:mH]
            out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v != 0}


def split_by_edge(P, idx):
    """split polynomial dict by exponent of coordinate idx"""
    lvl = {}
    for e, c in P.items():
        j = e[idx]
        rest = tuple(x for i, x in enumerate(e) if i != idx)
        lvl.setdefault(j, {})
        lvl[j][rest] = lvl[j].get(rest, 0) + c
    return {k: {e: c for e, c in v.items() if c != 0}
            for k, v in lvl.items()}


def dadd(P, Q):
    R = dict(P)
    for e, c in Q.items():
        R[e] = R.get(e, 0) + c
    return {k: v for k, v in R.items() if v != 0}


def dsub(P, Q):
    R = dict(P)
    for e, c in Q.items():
        R[e] = R.get(e, 0) - c
    return {k: v for k, v in R.items() if v != 0}


def main():
    # base: paw (0,1),(1,2),(2,0),(2,3) + leaves 4,5 attached to 2;
    # markers 0,1,2,3; g = 7. Add INTERNAL edge e = (4,5).
    base = [(0, 1), (1, 2), (2, 0), (2, 3), (2, 4), (2, 5)]
    n = 8
    g, a, b, y1, y2 = 7, 0, 1, 2, 3
    e = (4, 5)
    H_e = base + [e]
    C_plus = c11_poly_dict(n, H_e, g, a, b, y1, y2)
    lvl = split_by_edge(C_plus, len(base))   # by exponent of edge (4,5)
    C0 = lvl.get(0, {})
    C1 = lvl.get(1, {})
    C2 = lvl.get(2, {})
    C_base = c11_poly_dict(n, base, g, a, b, y1, y2)
    # contraction N/e: merge 5 -> 4 ((2,5) becomes a parallel (2,4))
    base_c = [(u if u != 5 else 4, v if v != 5 else 4)
              for (u, v) in base]
    n_c = 8
    C_contr = c11_poly_dict(n_c, base_c, g, a, b, y1, y2)
    print("C0 == C_base:", C0 == C_base)
    print("C2 == C_contr:", C2 == C_contr)
    if C2 != C_contr:
        print("  C2 keys:", len(C2), "C_contr keys:", len(C_contr))
        s1 = set(C2) - set(C_contr)
        s2 = set(C_contr) - set(C2)
        print("  in C2 not contr:", sorted(s1)[:5])
        print("  in contr not C2:", sorted(s2)[:5])
    B = C1
    negB = [(k, v) for k, v in B.items() if v < 0]
    print("B negative coefficients:", len(negB), negB[:5])
    print("B min:", min(B.values()) if B else None)


if __name__ == "__main__":
    main()
