# -*- coding: utf-8 -*-
"""
R1407f -- complement involution test: T(A) + T(A^c) >= 0 ?

For each config and each support E' (2-forest-splittable, stars inside),
enumerate all A in F(E') and test whether the complement pairing
A <-> E'\\A gives T(phi_A,gam_A) + T(phi_{A^c}, gam_{A^c}) >= 0.
If true everywhere, (II) follows immediately.

Also classify negative pairs by type pattern.

Usage: python research/r1407f_pairinvolution.py [maxH] [n]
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


def ftype(edges, mask, n, u, v, g, a, b):
    # local copy of r1371 ftype_of logic (edges, mask over edges)
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    def uni(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            par[rx] = ry
    for i, (uu, vv) in enumerate(edges):
        if mask >> i & 1:
            uni(uu, vv)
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
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (uu, vv) in enumerate(edges):
        if mask >> i & 1:
            rx, ry = find(uu), find(vv)
            if rx != ry:
                par[rx] = ry
    fg, fa, fb = find(g), find(a), find(b)
    gab = fg == fa
    gbb = fg == fb
    abb = fa == fb
    if gab and gbb:
        return "gab"
    if gab:
        return "ga"
    if gbb:
        return "gb"
    if abb:
        return "ab"
    return "sep"


def main(maxH=3, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    conf_tot = 0
    pair_tot = 0
    neg_pairs = []
    pat = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            u, vv = e
            allE = list(H) + list(star)
            m = len(allE)
            star_mask = 3 << (m - 2)
            conf_tot += 1
            for em in range(1 << m):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(m) if em >> i & 1]
                k = len(E)
                fs = set(forests(n, E))
                full = (1 << k) - 1
                seen = set()
                for am in range(1 << k):
                    if am not in fs:
                        continue
                    bm = full ^ am
                    if bm not in fs:
                        continue
                    key = min(am, bm)
                    if key in seen:
                        continue
                    seen.add(key)
                    ft = ftype(E, am, n, u, vv, g, a, b)
                    gt = gtype(E, bm, n, g, a, b)
                    T1 = Tval(ft, gt)
                    ft2 = ftype(E, bm, n, u, vv, g, a, b)
                    gt2 = gtype(E, am, n, g, a, b)
                    T2 = Tval(ft2, gt2)
                    pair_tot += 1
                    s = T1 + T2
                    if s < 0:
                        neg_pairs.append((maskH, tuple(e), em, am,
                                          (ft, gt), (ft2, gt2), s))
                    pat[((ft, gt), (ft2, gt2))] += 1
    print("== complement-involution pair test ==")
    print("  configs =", conf_tot, " unordered pairs =", pair_tot)
    print("  pairs with T(A)+T(A^c) < 0 :", len(neg_pairs))
    for row in neg_pairs[:20]:
        print("   NEG pair:", row)
    if not neg_pairs:
        print("  ALL PAIRS NONNEGATIVE -> (II) PROVED by complement pairing!")


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)
