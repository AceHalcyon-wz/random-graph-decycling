# -*- coding: utf-8 -*-
"""
R1412 -- dissection of the (N5) degree>=3 deletion step of lemma (II).

Machine n=7: g=6, a=0, b=1, y1=2, y2=3, free z in {4,5}; star=(6,2),(6,3);
H subset of pairs({0..5}); ghost e = non-edge.

For each support E' (contains both stars, admits a 2-forest split) with a free
vertex z of degree >= 3:
  * verify S0(E') >= S0(E1), E1 = E' - deg(z);
  * group splits of E' by their restriction (A1, A1bar) to E1;
  * per fiber: fiber_sum := sum over valid colorings S of D=deg(z) edges;
    base := T(phi(A1), gamma(A1bar));
  * report negative fibers, their types, and the fiber structure.

Usage: python research/r1412_n5_dissect.py [maxH]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests
from r1375_splitpos import TAB


def Tval(ft, gt):
    if ft == "ux":
        return 0
    return TAB[(ft, gt)]


def comps_find(edges, mask, n):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (uu, vv) in enumerate(edges):
        if mask >> i & 1:
            r1, r2 = find(uu), find(vv)
            if r1 != r2:
                par[r1] = r2
    return find


def ftype(edges, mask, n, u, v, g, a, b):
    find = comps_find(edges, mask, n)
    cu, cv = find(u), find(v)
    if cu == cv:
        return "ux"
    cg, ca, cb = find(g), find(a), find(b)

    def rep(c):
        return 'M' if c in (cu, cv) else c
    gab = rep(cg) == rep(ca)
    gbb = rep(cg) == rep(cb)
    abb = rep(ca) == rep(cb)
    if gab and gbb:
        return "gab"
    if gab:
        return "ga"
    if gbb:
        return "gb"
    if abb:
        return "ab"
    return "sep"


def gtype(edges, mask, n, g, a, b):
    find = comps_find(edges, mask, n)
    fg, fa, fb = find(g), find(a), find(b)
    if fg == fa and fg == fb:
        return "gab"
    if fg == fa:
        return "ga"
    if fg == fb:
        return "gb"
    if fa == fb:
        return "ab"
    return "sep"


def S0(E, e, n, g, a, b):
    fs = set(forests(n, E))
    k = len(E)
    full = (1 << k) - 1
    s = 0
    any_s = False
    for am in range(1 << k):
        if am not in fs:
            continue
        bm = full ^ am
        if bm not in fs:
            continue
        any_s = True
        ft = ftype(E, am, n, e[0], e[1], g, a, b)
        gt = gtype(E, bm, n, g, a, b)
        s += Tval(ft, gt)
    return s if any_s else None


def fiber_dissect(E, e, n, g, a, b, z):
    """Group S0(E) by (A1, A1bar) = split restricted to E1 = E - deg(z).

    Returns dict key->(base, fiber_sum, details)."""
    D = [ee for ee in E if z in ee]
    E1 = [ee for ee in E if z not in ee]
    k1 = len(E1)
    d = len(D)
    # reorder: E_re = E1 + D so masks follow (E1 bits, then D bits)
    E_re = E1 + D
    fs1 = set(forests(n, E1))
    fsE = set(forests(n, E_re))
    res = {}
    full1 = (1 << k1) - 1
    for a1m in fs1:
        b1m = full1 ^ a1m
        if b1m not in fs1:
            continue
        # extend: for each coloring S of D into A-side
        base = None
        fibers = []
        for S in range(1 << d):
            am = a1m | (S << k1)
            bm = b1m | ((((1 << d) - 1) ^ S) << k1)
            if am not in fsE or bm not in fsE:
                continue
            ft = ftype(E_re, am, n, e[0], e[1], g, a, b)
            gt = gtype(E_re, bm, n, g, a, b)
            fibers.append((S, ft, gt, Tval(ft, gt)))
        if not fibers:
            continue
        ft0 = ftype(E1, a1m, n, e[0], e[1], g, a, b)
        gt0 = gtype(E1, b1m, n, g, a, b)
        base = Tval(ft0, gt0)
        key = (a1m, b1m)
        res[key] = (base, sum(f[3] for f in fibers), fibers, (ft0, gt0))
    return res, D, E1


def main(maxH=3, n=7, maxshow=12):
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    pairs = list(itertools.combinations(range(6), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    examples = []
    tight = []
    for maskH in range(1 << len(pairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [pairs[i] for i in range(len(pairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2) if p not in Nedges]
        for e in cands:
            allE = list(H) + list(star)
            m = len(allE)
            star_mask = 3 << (m - 2)
            for em in range(1 << m):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(m) if em >> i & 1]
                deg = Counter()
                for (uu, vv) in E:
                    deg[uu] += 1
                    deg[vv] += 1
                for z in (4, 5):
                    if z in (e[0], e[1]):
                        continue
                    if deg[z] < 3:
                        continue
                    E1 = [ee for ee in E if z not in ee]
                    s0 = S0(E, e, n, g, a, b)
                    s1 = S0(E1, e, n, g, a, b)
                    if s0 is None:
                        continue
                    stat["cases"] += 1
                    if s1 is None:
                        stat["E1_nosplit"] += 1
                        continue
                    if s0 < s1:
                        stat["VIOL"] += 1
                    if s0 == s1:
                        stat["eq"] += 1
                    else:
                        stat["strict"] += 1
                    res, D, E1x = fiber_dissect(E, e, n, g, a, b, z)
                    for key, (base, fsum, fibers, t0) in res.items():
                        stat["fibers"] += 1
                        d = fsum - base
                        if d < 0:
                            stat["neg_fibers"] += 1
                            if len(examples) < maxshow:
                                examples.append((tuple(E), e, z, key, t0,
                                                 base, fsum, fibers, D))
                        if d == 0:
                            stat["zero_fibers"] += 1
                    # degenerate fibers (E1 split without extension)
                    fs1 = set(forests(n, E1x))
                    full1 = (1 << len(E1x)) - 1
                    for a1m in fs1:
                        if (full1 ^ a1m) in fs1 and (a1m, full1 ^ a1m) not in res:
                            stat["dropped_fibers"] += 1
    print("== R1412 (N5) dissection, maxH=%d ==" % maxH)
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("== negative fiber examples ==")
    for ex in examples:
        E, e, z, key, t0, base, fsum, fibers, D = ex
        print("  E'=", E, " e=", e, " z=", z)
        print("    D=", D, " fiber key(A1m,A1bar_m)=", key, " base(ft0,gt0)=", t0,
              " base=", base, " fiber_sum=", fsum)
        print("    fibers:", fibers)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    main(mh)
