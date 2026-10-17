# -*- coding: utf-8 -*-
"""
R1408c -- degree-2 contraction probe for the support lemma.

For supports E' where vertex x (=4, a non-mark) has degree 2 in E'
(neighbours u,w, edge uw not already present, and e does not touch x):
contract: E'' = E' - {xu, xw} + {uw}.  Compare S0(E') vs S0(E'').

If S0(E') >= S0(E'') (or a controlled relation holds), (II) reduces to
kernel supports (min degree >= 2 except marks).

Usage: python research/r1408c_contract.py [maxH] [n]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1407j_tightcensus import Tval, ftype, gtype
from r1341b_level3_lowerbound import forests


def S0(E, e, u, vv, n, g, a, b):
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
        ft = ftype(E, am, n, u, vv, g, a, b)
        gt = gtype(E, bm, n, g, a, b)
        s += Tval(ft, gt)
    return s if any_s else None


def main(maxH=3, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    viol = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        e_s = [p for p in itertools.combinations(range(n), 2)
               if p not in Nedges]
        for e in e_s:
            u, vv = e
            if x in e:
                continue
            allE = list(H) + list(star)
            m = len(allE)
            star_mask = 3 << (m - 2)
            for em in range(1 << m):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(m) if em >> i & 1]
                # degree of x in E
                inc = [ee for ee in E if x in ee]
                if len(inc) != 2:
                    continue
                u_, w_ = [q for ee in inc for q in ee if q != x]
                if u_ == w_:
                    continue
                if (u_, w_) in E or (w_, u_) in E:
                    continue                       # parallel edge case: skip
                E2 = [ee for ee in E if x not in ee] + [(u_, w_)]
                s1 = S0(E, e, u, vv, n, g, a, b)
                s2 = S0(E2, e, u, vv, n, g, a, b)
                if s1 is None or s2 is None:
                    stat["no_split"] += 1
                    continue
                if s2 > s1:
                    stat["up"] += 1
                elif s2 == s1:
                    stat["equal"] += 1
                else:
                    stat["down"] += 1
                    if len(viol) < 12:
                        viol.append((maskH, tuple(e), em, s1, s2, u_, w_))
    print("== deg-2 contraction probe (vertex x=4) ==")
    print("  up:", stat["up"], " equal:", stat["equal"], " down:", stat["down"],
          " no_split:", stat["no_split"])
    for q in viol:
        print("   DOWN:", q)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)
