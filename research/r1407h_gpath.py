# -*- coding: utf-8 -*-
"""
R1407h -- g-to-a / g-to-b path transfer for negative cells (support level).

For each support E' and each negative cell A (phi or gamma = (gab, sep)):
  * if phi_A = gab  (f = A side carries e): find the g->a path in f + ghost e
    (if g~a) and the g->b path; move the path's edges (star edges included,
    ghost excluded) OUT of A  (direction f -> G).
  * if gamma_A = gab (G side): find the g->a / g->b path in G and move its
    edges INTO A  (direction G -> f).
Check legality (both sides stay forests), landing type pair and T value;
report coverage (>=1 variant landing at T>=1), landing distribution,
and collisions of landings.

Usage: python research/r1407h_gpath.py [maxH] [n]
"""
import sys
import itertools
from collections import deque, Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests
from r1375_splitpos import TAB

GHOST = -1


def Tval(ft, gt):
    if ft == "ux":
        return 0
    return TAB[(ft, gt)]


def comps_of(edges, mask, n):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (uu, vv) in enumerate(edges):
        if mask >> i & 1:
            a_, b_ = find(uu), find(vv)
            if a_ != b_:
                par[a_] = b_
    return find


def ftype(edges, mask, n, u, v, g, a, b):
    find = comps_of(edges, mask, n)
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
    find = comps_of(edges, mask, n)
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


def find_path(edges, mask, ext_edge, x, y):
    adj = {}
    for i, (uu, vv) in enumerate(edges):
        if mask >> i & 1:
            adj.setdefault(uu, []).append((vv, i))
            adj.setdefault(vv, []).append((uu, i))
    if ext_edge is not None:
        uu, vv = ext_edge
        adj.setdefault(uu, []).append((vv, GHOST))
        adj.setdefault(vv, []).append((uu, GHOST))
    if x == y:
        return []
    prev = {x: None}
    dq = deque([x])
    while dq:
        c = dq.popleft()
        for (w, i) in adj.get(c, []):
            if w not in prev:
                prev[w] = (c, i)
                dq.append(w)
    if y not in prev:
        return None
    path = []
    c = y
    while prev[c] is not None:
        p, i = prev[c]
        path.append(i)
        c = p
    return path[::-1]


def main(maxH=3, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    cov = Counter()
    land = Counter()
    neg_tot = 0
    collide = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        e_s = [p for p in itertools.combinations(range(n), 2)
               if p not in Nedges]
        for e in e_s:
            u, vv = e
            allE = list(H) + list(star)
            m = len(allE)
            star_mask = 3 << (m - 2)
            for em in range(1 << m):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(m) if em >> i & 1]
                k = len(E)
                fs = set(forests(n, E))
                full = (1 << k) - 1
                cells = {}
                for am in range(1 << k):
                    if am not in fs:
                        continue
                    bm = full ^ am
                    if bm not in fs:
                        continue
                    ft = ftype(E, am, n, u, vv, g, a, b)
                    gt = gtype(E, bm, n, g, a, b)
                    cells[am] = (ft, gt, Tval(ft, gt))
                for am, (ft, gt, T) in cells.items():
                    if T != -1:
                        continue
                    neg_tot += 1
                    bm = full ^ am
                    landings = set()
                    if ft == "gab":
                        for tgt in (a, b):
                            # path in f + ghost
                            P = find_path(E, am, e, g, tgt)
                            if P is None:
                                cov[("path_missing", tgt)] += 1
                                continue
                            segs = [i for i in P if i >= 0]
                            if not segs:
                                cov[("empty_seg", tgt)] += 1
                                continue
                            mm = 0
                            for i in segs:
                                mm |= (1 << i)
                            if mm & ~am:
                                cov[("not_subset", tgt)] += 1
                                continue
                            am2 = am ^ mm
                            bm2 = bm | mm
                            if am2 not in fs or bm2 not in fs:
                                cov[("illegal", tgt)] += 1
                                continue
                            ft2 = ftype(E, am2, n, u, vv, g, a, b)
                            gt2 = gtype(E, bm2, n, g, a, b)
                            T2 = Tval(ft2, gt2)
                            cov[("legal", tgt)] += 1
                            land[("f", tgt, T2)] += 1
                            if T2 >= 1:
                                landings.add(am2)
                    else:  # gt == "gab", gamma on G side (no ghost in G)
                        for tgt in (a, b):
                            P = find_path(E, bm, None, g, tgt)
                            if P is None:
                                cov[("path_missing", tgt)] += 1
                                continue
                            mm = 0
                            for i in P:
                                mm |= (1 << i)
                            if mm & ~bm:
                                cov[("not_subset", tgt)] += 1
                                continue
                            am2 = am | mm
                            bm2 = bm ^ mm
                            if am2 not in fs or bm2 not in fs:
                                cov[("illegal", tgt)] += 1
                                continue
                            ft2 = ftype(E, am2, n, u, vv, g, a, b)
                            gt2 = gtype(E, bm2, n, g, a, b)
                            T2 = Tval(ft2, gt2)
                            cov[("legal", tgt)] += 1
                            land[("G", tgt, T2)] += 1
                            if T2 >= 1:
                                landings.add(am2)
                    if landings:
                        cov[("covered", gt)] += 1
                    else:
                        cov[("uncovered", gt)] += 1
                    # count collisions: need stable ids; do per support below
    print("== g-path transfer coverage ==")
    print("  negative cells =", neg_tot)
    for kk in sorted(cov):
        print("   ", kk, cov[kk])
    print("== landing T distribution ==")
    for kk in sorted(land):
        print("   ", kk, land[kk])


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)
