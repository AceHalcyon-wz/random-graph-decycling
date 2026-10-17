# -*- coding: utf-8 -*-
"""
R1407c -- full-split lemma for EVERY support E' subset of W (superset of the
two star edges), i.e. the actual obligation behind R1380:

  for all E' with {g y1, g y2} subset of E' and E' admitting a 2-forest split:
      S0(E') = sum_{A subset E', A and E'\\A both forests} T(phi_A, gam_{E'\\A}) >= 0

Also reports per-config totals and any negative S0(E').

Usage: python research/r1407c_supports.py [maxH] [n]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1, ftype_of, gtype_of
from r1341b_level3_lowerbound import forests
from r1375_splitpos import TAB


def Tval(ft, gt):
    if ft == "ux":
        return 0
    return TAB[(ft, gt)]


def main(maxH=3, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    conf_tot = 0
    ep_tot = 0
    neg_ep = []
    neg_cells_tot = 0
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
            # enumerate supports E' (subsets of W containing both stars)
            for em in range(1 << m):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(m) if em >> i & 1]
                # 2-forest splits of E
                fs = set(forests(n, E))
                s0 = 0
                any_split = False
                # enumerate A over subsets of E: rely on forestness both sides
                # (dfs over subsets, pruned by forest check)
                k = len(E)
                for am in range(1 << k):
                    if am not in fs:
                        continue
                    bm = ((1 << k) - 1) ^ am
                    if bm not in fs:
                        continue
                    any_split = True
                    ft = ftype_of(n, E, am, u, vv, g, a, b)
                    gt = gtype_of(n, E, bm, g, a, b)
                    T = Tval(ft, gt)
                    s0 += T
                    if T == -1:
                        neg_cells_tot += 1
                if any_split:
                    ep_tot += 1
                    if s0 < 0:
                        neg_ep.append((maskH, tuple(e), em, s0))
    print("== full-split lemma over all supports E' ==")
    print("  configs =", conf_tot)
    print("  supports with a 2-forest split =", ep_tot)
    print("  neg cells seen =", neg_cells_tot)
    print("  supports with S0(E') < 0 =", len(neg_ep))
    for row in neg_ep[:15]:
        print("   NEG:", row)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)
