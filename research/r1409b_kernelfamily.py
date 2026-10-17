# -*- coding: utf-8 -*-
"""
R1409b -- exhaustive kernel-family verification for (II).  (v2, blocked by (u,v))

For each ghost pair e = (u,v) (u,v protected):
  allow_verts = {a,b,y1,y2} | ({4,5} & {u,v})          [g=6 never in H]
  enumerate all EK subsets of pairs(allow_verts), E = EK | star
  verify S0(E, e) >= 0 whenever a 2-forest split exists.

This covers every irreducible kernel: after leaf/degree-2/degree>=3
reductions, the only surviving non-mark vertices can be u and v.

Usage: python research/r1409b_kernelfamily.py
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


def main():
    n = 7
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    star = [(g, y1), (g, y2)]
    stat = Counter()
    bad = []
    tot = 0
    vmin = Counter()
    for (u, v) in itertools.combinations(range(n), 2):
        # allow set for H edges
        allow = {0, 1, 2, 3} | ({4, 5} & {u, v})
        pp = [p for p in itertools.combinations(sorted(allow), 2)]
        for maskK in range(1 << len(pp)):
            EK = [pp[i] for i in range(len(pp)) if maskK >> i & 1]
            Eset = set(map(frozenset, EK))
            if frozenset((u, v)) in Eset:
                continue
            E = EK + list(star)
            s0 = S0(E, (u, v), n, g, a, b)
            if s0 is None:
                continue
            tot += 1
            if s0 < 0:
                stat["VIOLATION"] += 1
                bad.append((tuple(EK), (u, v), s0))
            else:
                stat["ok"] += 1
                vmin[min(s0, 100)] += 1
    print("== kernel family exhaustive verification (v2) ==")
    print("  instances with a split =", tot, " violations =", stat["VIOLATION"])
    for q in bad[:12]:
        print("   NEG:", q)


if __name__ == "__main__":
    main()
