# -*- coding: utf-8 -*-
"""
R1407j -- census of TIGHT supports (M = R, i.e. S0 = 0 with M > 0).

For each support E': M = #(gab,sep)+#(sep,gab); R = weighted count of the
10 positive slots.  Tight <=> M == R.  Collect shape statistics:
  e-type, |E'|, R slot distribution, star allocation patterns,
  number of zero cells;  print full tables of a few representatives.

Usage: python research/r1407j_tightcensus.py [maxH] [n] [nprint]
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


def comps_of(edges, mask, n):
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
    if fg == fa and fg == fb:
        return "gab"
    if fg == fa:
        return "ga"
    if fg == fb:
        return "gb"
    if fa == fb:
        return "ab"
    return "sep"


def etype(e, g, a, b, y1, y2):
    s = set(e)
    if g in s:
        return "touch_g"
    if a in s and b in s:
        return "C_ab"
    if a in s or b in s:
        return "B_touch_ab"
    if y1 in s or y2 in s:
        return "touch_y"
    return "A_plain"


def main(maxH=3, n=6, nprint=4):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    cnt = Counter()
    reps = []
    tight_tot = 0
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        e_s = [p for p in itertools.combinations(range(n), 2)
               if p not in Nedges]
        for e in e_s:
            u, vv = e
            et = etype(e, g, a, b, y1, y2)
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
                M = 0
                R = 0
                Rslots = Counter()
                zeron = 0
                cells = []
                for am in range(1 << k):
                    if am not in fs:
                        continue
                    bm = full ^ am
                    if bm not in fs:
                        continue
                    ft = ftype(E, am, n, u, vv, g, a, b)
                    gt = gtype(E, bm, n, g, a, b)
                    T = Tval(ft, gt)
                    cells.append((am, ft, gt, T))
                    if T == -1:
                        M += 1
                    if T == 2:
                        R += 2
                        Rslots[(ft, gt)] += 2
                    elif T == 1:
                        R += 1
                        Rslots[(ft, gt)] += 1
                    if T == 0:
                        zeron += 1
                if M > 0 and M == R:
                    tight_tot += 1
                    cnt[("et", et)] += 1
                    cnt[("k", k)] += 1
                    for slot in Rslots:
                        cnt[("slot", slot)] += 1
                    cnt[("M", M)] += 1
                    if len(reps) < 200:
                        reps.append((k, et, tuple(e), em, M, dict(Rslots), zeron, cells))
    print("== tight supports census ==")
    print("  tight supports =", tight_tot)
    for kk in sorted(cnt, key=lambda z: (z[0], str(z[1]))):
        print("   ", kk, cnt[kk])
    reps.sort(key=lambda r: (r[0], r[4]))
    print("== representatives ==")
    shown = 0
    seen_sig = set()
    for (k, et, e, em, M, slots, zeron, cells) in reps:
        sig = (k, et, tuple(sorted(slots)))
        if sig in seen_sig:
            continue
        seen_sig.add(sig)
        print("---- |E'|=%d  etype=%s  e=%s  em=%s  M=%d  Rslots=%s  zeros=%d" %
              (k, et, e, format(em, "0%db" % max(k, 1)), M, slots, zeron))
        for (am, ft, gt, T) in sorted(cells):
            mark = " NEG" if T == -1 else (" pos" if T >= 1 else "")
            print("    A=%s (%s,%s) T=%+d%s" %
                  (format(am, "0%db" % k), ft, gt, T, mark))
        shown += 1
        if shown >= nprint:
            break


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    np_ = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    main(mh, nn, np_)
