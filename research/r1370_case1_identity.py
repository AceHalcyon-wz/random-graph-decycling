# -*- coding: utf-8 -*-
"""
R1370 -- case-1 class identities: a1 =?= A1[u!~v]  (and a2, s1).

Claim under test (R1354-D): with e = (u,v) touching no marker,
   a1 := [r=1] A1_f  ==  A1[u!~v]   (class computed on N, restricted u!~v)
where A1_f is the A1-class polynomial of N+e with the e-coordinate kept
as leading power r.

Analytic prediction: the identity can FAIL via "crossing" forests
   f: u!~v, g~u & v~a  (or g~v & u~a)   [then g~a already in f]
   f: u!~v, g~u & v~b  (or ...)         [for a2]
   f: u!~v, S(f) and the new edge e creates one of g~a, g~b, a~b  [for s1]
because adding e changes the (g,a,b)-connectivity.  z1 = Z[u!~v] is exact.

This script: enumerate random small graphs, compare all four pairs, and
directly count the predicted crossing corrections.

Usage: python research/r1370_case1_identity.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1354c_b_verify import classes_star, strip


def restrict_uv(n, Hlist, star, g, a, b, u, v, want):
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
            cls = "Ta"
        elif gbb:
            cls = "Tb"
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
        if take:
            out[ex] = out.get(ex, 0) + 1
    return out


def crossing_counts(n, Hlist, star, g, a, b, u, v):
    """count forests f of N with u!~v where adding e=(u,v) changes class."""
    edges = Hlist + star
    cr_a1 = cr_a2 = cr_s1 = 0
    cr_a1b = cr_a2b = cr_s1b = 0
    for mask in forests(n, edges):
        find = comps(n, edges, mask)
        if find(u) == find(v):
            continue
        cg, ca, cb = find(g), find(a), find(b)
        gab, gbb, abb = cg == ca, cg == cb, ca == cb
        # class of f
        A1 = 1 if (not gab) else 0
        A2 = 1 if (not gbb) else 0
        S = 1 if (not gab and not gbb and not abb) else 0
        # connectivity after adding e: merges comp(u), comp(v)
        cu, cv = find(u), find(v)
        def rel(x, y):
            cx, cy, ux, uy = find(x), find(y), find(u), find(v)
            if {cx, cy} <= {cx, cy}:
                pass
            # new connectivity: components of x,y merged iff one is cu other cv
            if cx == cy:
                return True
            sx = {cx, cu, cv}
            sy = {cy, cu, cv}
            # after merge, comp(cu) and comp(cv) become one
            def rep(c):
                return 'M' if c in (cu, cv) else c
            return rep(cx) == rep(cy)
        gab2 = rel(g, a)
        gbb2 = rel(g, b)
        abb2 = rel(a, b)
        A1n2 = 1 if (not gab2) else 0
        A2n2 = 1 if (not gbb2) else 0
        S2 = 1 if (not gab2 and not gbb2 and not abb2) else 0
        if A1 and not A1n2:
            cr_a1 += 1
        if A2 and not A2n2:
            cr_a2 += 1
        if S and not S2:
            cr_s1 += 1
        if A1 and not A1n2:
            cr_a1b += 1
        if A2 and not A2n2:
            cr_a2b += 1
        if S and not S2:
            cr_s1b += 1
    return cr_a1, cr_a2, cr_s1


def main(trials=60, seed=1370):
    rnd = random.Random(seed)
    n = 7
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    ns = [4, 5]
    stat = dict(ok=0, fail=0)
    bad1 = bad2 = bads = badz = 0
    shown = 0
    crmismatch = 0
    for trial in range(trials):
        u, v = sorted(rnd.sample(ns, 2))
        e = (u, v)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 6)))
        star = [(g, y1), (g, y2)]
        A1f, A2f, Zf, Sf = classes_star(n, H + [e], star, g, a, b,
                                        eidx=len(H))
        a1 = strip(A1f, 1)
        a2 = strip(A2f, 1)
        z1 = strip(Zf, 1)
        s1 = strip(Sf, 1)
        A1uv = restrict_uv(n, H, star, g, a, b, u, v, 'A1')
        A2uv = restrict_uv(n, H, star, g, a, b, u, v, 'A2')
        Zuv = restrict_uv(n, H, star, g, a, b, u, v, 'Z')
        Suv = restrict_uv(n, H, star, g, a, b, u, v, 'S')
        cr_a1, cr_a2, cr_s1 = crossing_counts(n, H, star, g, a, b, u, v)
        # corrected identities: a1 == A1uv - cr_a1 (as value at w=1), etc.
        v_a1 = sum(a1.values())
        v_A1 = sum(A1uv.values())
        v_a2 = sum(a2.values())
        v_A2 = sum(A2uv.values())
        v_s1 = sum(s1.values())
        v_S = sum(Suv.values())
        v_z1 = sum(z1.values())
        v_Z = sum(Zuv.values())
        ok_a1 = (a1 == A1uv)
        ok_a2 = (a2 == A2uv)
        ok_s1 = (s1 == Suv)
        ok_z = (z1 == Zuv)
        if not ok_a1:
            bad1 += 1
        if not ok_a2:
            bad2 += 1
        if not ok_s1:
            bads += 1
        if not ok_z:
            badz += 1
        # value check of corrected identity
        if v_a1 != v_A1 - cr_a1 or v_a2 != v_A2 - cr_a2 or \
           v_s1 != v_S - cr_s1:
            crmismatch += 1
            if crmismatch <= 4:
                print("CR-MISMATCH", H, e,
                      (v_a1, v_A1 - cr_a1), (v_a2, v_A2 - cr_a2),
                      (v_s1, v_S - cr_s1))
        if not (ok_a1 and ok_a2 and ok_s1 and ok_z):
            stat['fail'] += 1
            if shown < 5:
                shown += 1
                print(f"FAIL trial {trial}: H={H} e={e}")
                print(f"   a1==A1uv: {ok_a1} ({v_a1} vs {v_A1}), "
                      f"cr_a1={cr_a1}")
                print(f"   a2==A2uv: {ok_a2} ({v_a2} vs {v_A2}), "
                      f"cr_a2={cr_a2}")
                print(f"   s1==Suv : {ok_s1} ({v_s1} vs {v_S}), "
                      f"cr_s1={cr_s1}")
                print(f"   z1==Zuv : {ok_z} ({v_z1} vs {v_Z})")
        else:
            stat['ok'] += 1
    print(f"== R1370: ok {stat['ok']} fail {stat['fail']} "
          f"(a1 fails {bad1}, a2 {bad2}, s1 {bads}, z {badz}); "
          f"crossing-formula mismatches {crmismatch} ==")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1370
    main(tr, sd)
