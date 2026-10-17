# -*- coding: utf-8 -*-
"""
R1354-C -- FINAL verification harness for the B formula (unified data path).

Chain (all exact integer polynomials):
  S1  sanity:      exp0(A1f) == A1(N)   (and A2, Z, S)
  S2  full:        rebuild(A1f,A2f,Zf,Sf) == engine D_g(N+e)
  S3  r=1 slice:   [r=1] rebuild == C1(engine)
  S4  formula:     a1*A2n + A1n*a2 - z1*Sn - Zn*s1 == C1(engine)
where a1 = [r=1]A1f etc.  If S1/S2 pass but S4 fails, print the first
differing key with both coefficients.

Usage: python research/r1354c_b_verify.py
"""
import sys

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly


def classes_star(n, Hlist, star, g, a, b, eidx=None):
    """(g,a,b)-classes of the FULL graph (with star edges); if eidx given,
    the coordinate at eidx is popped and stored as the leading power r."""
    edges = Hlist + star
    A1 = {}
    A2 = {}
    Z = {}
    S = {}
    for mask in forests(n, edges):
        find = comps(n, edges, mask)
        cg, ca, cb = find(g), find(a), find(b)
        gab, gbb, abb = cg == ca, cg == cb, ca == cb
        ex = list(monom(len(edges), mask))
        r = ex.pop(eidx) if eidx is not None else 0
        key = (r, tuple(ex))
        Z[key] = Z.get(key, 0) + 1
        if gab and gbb:
            pass
        elif gab:
            A2[key] = A2.get(key, 0) + 1
        elif gbb:
            A1[key] = A1.get(key, 0) + 1
        elif abb:
            A1[key] = A1.get(key, 0) + 1
            A2[key] = A2.get(key, 0) + 1
        else:
            A1[key] = A1.get(key, 0) + 1
            A2[key] = A2.get(key, 0) + 1
            S[key] = S.get(key, 0) + 1
    return A1, A2, Z, S


def strip(P, r):
    return {k[1]: v for k, v in P.items() if k[0] == r and v != 0}


def mul(P, Q):
    R = {}
    for e1, c1 in P.items():
        for e2, c2 in Q.items():
            ee = tuple(x + y for x, y in zip(e1, e2))
            R[ee] = R.get(ee, 0) + c1 * c2
    return {k: v for k, v in R.items() if v != 0}


def add(P, Q, s=1):
    R = dict(P)
    for ee, c in Q.items():
        R[ee] = R.get(ee, 0) + s * c
    return {k: v for k, v in R.items() if v != 0}


def mul3(P, Q):
    R = {}
    for k1, c1 in P.items():
        for k2, c2 in Q.items():
            key = (k1[0] + k2[0],
                   tuple(x + y for x, y in zip(k1[1], k2[1])))
            R[key] = R.get(key, 0) + c1 * c2
    return {k: v for k, v in R.items() if v != 0}


def main():
    n = 6
    H = [(0, 1), (1, 2), (2, 3), (3, 0)]
    e = (1, 3)
    g, a, b, y1, y2 = 5, 0, 1, 2, 3
    star = [(g, y1), (g, y2)]

    A1f, A2f, Zf, Sf = classes_star(n, H + [e], star, g, a, b,
                                    eidx=len(H))
    A1n, A2n, Zn, Sn = classes_star(n, H, star, g, a, b)
    # S1
    ok1 = all(strip(Af, 0) == strip(An, 0)
              for Af, An in ((A1f, A1n), (A2f, A2n),
                             (Zf, Zn), (Sf, Sn)))
    print("S1 sanity exp0==N:", ok1)
    # S2
    reb = add(mul3(A1f, A2f), mul3(Zf, Sf), -1)
    Dg_eng, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
    eng7 = {}
    for ee, c in Dg_eng.items():
        key = (ee[4], tuple(ee[:4]) + tuple(ee[5:]))
        eng7[key] = eng7.get(key, 0) + c
    eng7 = {k: v for k, v in eng7.items() if v != 0}
    print("S2 full rebuild==engine:", reb == eng7,
          len(reb), len(eng7))
    # S3
    r1reb = {k[1]: v for k, v in reb.items() if k[0] == 1 and v != 0}
    C1 = {}
    for ee, c in Dg_eng.items():
        if ee[4] == 1:
            key = tuple(ee[:4]) + tuple(ee[5:])
            C1[key] = C1.get(key, 0) + c
    C1 = {k: v for k, v in C1.items() if v != 0}
    print("S3 r=1 slice == C1(engine):", r1reb == C1,
          len(r1reb), len(C1))
    # S4
    a1, a2, z1, s1 = strip(A1f, 1), strip(A2f, 1), strip(Zf, 1), \
        strip(Sf, 1)
    lhs = add(mul(a1, strip(A2n, 0)), mul(strip(A1n, 0), a2))
    rhs = add(mul(z1, strip(Sn, 0)), mul(strip(Zn, 0), s1))
    pred = add(lhs, rhs, -1)
    ok4 = (pred == C1)
    print("S4 formula == C1:", ok4, len(pred), len(C1))
    if not ok4:
        keys = sorted(set(pred) | set(C1))
        cnt = 0
        for k in keys:
            pv, cv = pred.get(k, 0), C1.get(k, 0)
            if pv != cv:
                print("   diff:", k, "pred", pv, "C1", cv)
                cnt += 1
                if cnt >= 6:
                    break
        print("   total diff keys:",
              sum(1 for k in keys
                  if pred.get(k, 0) != C1.get(k, 0)))


if __name__ == "__main__":
    main()
