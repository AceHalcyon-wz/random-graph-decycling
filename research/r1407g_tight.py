# -*- coding: utf-8 -*-
"""
R1407g -- tight-example anatomy for the support lemma (II).

Enumerate supports E' (superset of stars, 2-forest-splittable) over small
configs; pick the smallest supports with S0 = 0 and few negative cells;
print the full cell table (split, phi, gamma, T) to expose the pairing
mechanism between negative and positive cells.

Usage: python research/r1407g_tight.py [maxH] [n] [nprint]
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


def main(maxH=3, n=6, nprint=5):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    cand_list = []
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
                if k > 5:
                    continue
                fs = set(forests(n, E))
                full = (1 << k) - 1
                cells = []
                for am in range(1 << k):
                    if am not in fs:
                        continue
                    bm = full ^ am
                    if bm not in fs:
                        continue
                    ft = ftype(E, am, n, u, vv, g, a, b)
                    gt = gtype(E, bm, n, g, a, b)
                    cells.append((am, ft, gt, Tval(ft, gt)))
                if not cells:
                    continue
                s0 = sum(c[3] for c in cells)
                nneg = sum(1 for c in cells if c[3] == -1)
                npos = sum(1 for c in cells if c[3] >= 1)
                if s0 == 0 and 0 < nneg and k <= 4:
                    cand_list.append((k, nneg, maskH, e, em, E, u, vv, cells))
    cand_list.sort(key=lambda r: (r[0], r[1]))
    print("== tight examples (S0=0, minimal) ==")
    print("  total candidates:", len(cand_list))
    for (k, nneg, maskH, e, em, E, u, vv, cells) in cand_list[:nprint]:
        print("---- |E'|=%d  nneg=%d  H=%s  e=%s  E'=%s" %
              (k, nneg,
               [npairs[i] for i in range(len(npairs)) if maskH >> i & 1],
               e, E))
        for (am, ft, gt, T) in sorted(cells):
            mark = " <== NEG" if T == -1 else (" (pos)" if T >= 1 else "")
            print("    A=%s  (phi,gamma)=(%s,%s)  T=%+d%s" %
                  (format(am, "0%db" % k), ft, gt, T, mark))


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    np_ = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    main(mh, nn, np_)
