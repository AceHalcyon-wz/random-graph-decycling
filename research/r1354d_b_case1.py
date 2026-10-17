# -*- coding: utf-8 -*-
"""
R1354-D -- B-lemma, case 1 (e not incident to a, b, g): structure and the
residual single comparison.

Setup: e = (u,v) an internal non-edge with u,v ordinary (not a,b,g and
not the star neighbours necessary... y1,y2 allowed but exclude here).
Claim (to verify):
  a1 = A1[u!~v],  a2 = A2[u!~v],  z1 = Z[u!~v],  s1 = S[u!~v]
where X[u!~v] restricts the class X of H (the graph WITHOUT e) to forests
with u !~ v (so that f + e stays aforest).
Then B = 2( [d1d2](A1uv*A2) - [d1d2](Zuv*S) ), and splitting
A2 = S + Q (Q = P+Ta), Zuv = A1uv + R (R = (Ta+J)[u!~v]):
  residual  <=>  [d1d2](A1uv*Q)  >=  [d1d2](R*S).

This script: (1) verifies the four class identities; (2) verifies the B
formula; (3) verifies the split identity; (4) reports coefficientwise
signs of the two residual sides.

Usage: python research/r1354d_b_case1.py
"""
import sys

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly
from r1354c_b_verify import classes_star, strip, mul, add


def restrict_uv(n, Hlist, star, g, a, b, u, v, want):
    """class sum of the graph Hlist+star restricted to forests with u!~v.
    want in {'A1','A2','Z','S','R','Q'}"""
    edges = Hlist + star
    out = {}
    for mask in forests(n, edges):
        find = comps(n, edges, mask)
        if find(u) == find(v):
            continue
        cg, ca, cb = find(g), find(a), find(b)
        gab, gbb, abb = cg == ca, cg == cb, ca == cb
        ex = monom(len(edges), mask)
        if gab and gbb:
            cls = "J"
        elif gab:
            cls = "Ta"       # g~a, b sep -> A2 non-S part
        elif gbb:
            cls = "Tb"       # g~b, a sep -> A1 non-S part
        elif abb:
            cls = "P"
        else:
            cls = "S"
        take = False
        if want == 'Z':
            take = True
        elif want == 'A1':
            take = cls in ("Tb", "P", "S")
        elif want == 'A2':
            take = cls in ("Ta", "P", "S")
        elif want == 'S':
            take = cls == "S"
        elif want == 'R':
            take = cls in ("Ta", "J")
        elif want == 'Q':
            take = cls in ("Ta", "P")
        if take:
            out[ex] = out.get(ex, 0) + 1
    return out


def main():
    # graph: paw 0-1-2-0, 2-3; plus 2-4, 2-5, 4-6; markers a=0,b=1,y1=2,y2=3
    # u=4, v=5: both attached to 2, (4,5) NOT an edge. g = 7.
    n = 8
    H = [(0, 1), (1, 2), (2, 0), (2, 3), (2, 4), (2, 5), (4, 6)]
    e = (4, 5)
    g, a, b, y1, y2 = 7, 0, 1, 2, 3
    star = [(g, y1), (g, y2)]
    u, v = e

    A1f, A2f, Zf, Sf = classes_star(n, H + [e], star, g, a, b,
                                    eidx=len(H))
    A1n, A2n, Zn, Sn = classes_star(n, H, star, g, a, b)
    a1 = strip(A1f, 1)
    a2 = strip(A2f, 1)
    z1 = strip(Zf, 1)
    s1 = strip(Sf, 1)

    A1uv = restrict_uv(n, H, star, g, a, b, u, v, 'A1')
    A2uv = restrict_uv(n, H, star, g, a, b, u, v, 'A2')
    Zuv = restrict_uv(n, H, star, g, a, b, u, v, 'Z')
    Suv = restrict_uv(n, H, star, g, a, b, u, v, 'S')
    Ruv = restrict_uv(n, H, star, g, a, b, u, v, 'R')
    Quv = restrict_uv(n, H, star, g, a, b, u, v, 'Q')

    print("S-a1: a1 == A1[u!~v]:", a1 == A1uv, len(a1), len(A1uv))
    print("S-a2: a2 == A2[u!~v]:", a2 == A2uv, len(a2), len(A2uv))
    print("S-z1: z1 == Z[u!~v]:", z1 == Zuv, len(z1), len(Zuv))
    print("S-s1: s1 == S[u!~v]:", s1 == Suv, len(s1), len(Suv))

    # engine C1 and B
    Dg, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
    C1 = {}
    for ee, c in Dg.items():
        if ee[mH - 1] == 1:
            key = tuple(ee[:mH - 1]) + tuple(ee[mH:])
            C1[key] = C1.get(key, 0) + c
    C1 = {k: v for k, v in C1.items() if v != 0}

    def keyd1d2(P):
        out = {}
        for ee, c in P.items():
            if ee[-2] == 1 and ee[-1] == 1:
                k = ee[:-2]
                out[k] = out.get(k, 0) + c
        return {k: v for k, v in out.items() if v != 0}

    B_eng = keyd1d2(C1)

    # (2) B formula symmetric form: 2([d1d2](A1uv*A2) - [d1d2](Zuv*S))
    T1 = keyd1d2(mul(A1uv, strip(A2n, 0)))
    T2 = keyd1d2(mul(Zuv, strip(Sn, 0)))
    Bp = {k: 2 * v for k, v in T1.items()}
    for k, v in T2.items():
        Bp[k] = Bp.get(k, 0) - 2 * v
    Bp = {k: v for k, v in Bp.items() if v != 0}
    print("S-B: B == 2(T1-T2):", Bp == B_eng, len(Bp), len(B_eng))

    # (3) split identity with FULL Q (no u!~v restriction):
    # A2_full = S_full + Q_full ;  T1 = A1Sfull + [d1d2](A1uv*Q_full)
    Sfull = strip(Sn, 0)
    A2full = strip(A2n, 0)
    Qfull = dict(A2full)
    for k, v_ in Sfull.items():
        Qfull[k] = Qfull.get(k, 0) - v_
    Qfull = {k: v_ for k, v_ in Qfull.items() if v_ != 0}
    A1S = keyd1d2(mul(A1uv, Sfull))
    A1Q = keyd1d2(mul(A1uv, Qfull))
    RS = keyd1d2(mul(Ruv, Sfull))

    def dadd(P, Q):
        R = dict(P)
        for k, v_ in Q.items():
            R[k] = R.get(k, 0) + v_
        return {k: v_ for k, v_ in R.items() if v_ != 0}

    print("S-split1: T1 == A1S+A1Q:", dadd(A1S, A1Q) == T1)
    Zrel = dict(A1uv)
    for k, v_ in Ruv.items():
        Zrel[k] = Zrel.get(k, 0) + v_
    print("S-uv: Z[u!~v] == A1[u!~v]+R:", Zrel == Zuv)
    T2b = dadd(A1S, RS)
    print("S-split2: T2 == A1S+RS:", T2b == T2)
    # (4) residual: A1Q vs RS coefficientwise
    nq1 = sum(1 for v_ in A1Q.values() if v_ < 0)
    nq2 = sum(1 for v_ in RS.values() if v_ < 0)
    print("residual sides negs:", nq1, nq2)
    keys = set(A1Q) | set(RS)
    fails = [k for k in keys if A1Q.get(k, 0) < RS.get(k, 0)]
    print("residual A1Q >= RS coefficientwise:", len(fails) == 0,
          "fails:", len(fails), fails[:4])


if __name__ == "__main__":
    main()
