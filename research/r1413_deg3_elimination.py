# -*- coding: utf-8 -*-
"""
R1413 -- hunt for an EXACT elimination identity for degree>=3 free vertices
in the (N5) step of lemma (II).

Idea: replace star(z) (z free vertex, deg d>=3, edges z-p_i) by a path on the
neighbours p_1-...-p_d (all orderings if d<=4), and compare S0 values.

For every case (E', e) with z deg>=3:
  * s0 = S0(E'), s1 = S0(E1) with E1 = E' - deg(z)  (must have s0 >= s1)
  * for every ordering pi of neighbours: Ep = E1 + path edges along pi
      - report S0(Ep) (None if no split), and diffs (s0 - s1, s0 - sp, sp - s1)
If some ordering gives sp == s0 for all cases (or a clean relation), we have
an exact elimination.

Usage: python research/r1413_deg3_elimination.py [maxH]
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
        s += Tval(ftype(E, am, n, e[0], e[1], g, a, b),
                  gtype(E, bm, n, g, a, b))
    return s if any_s else None


def main(maxH=4, n=7):
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    pairs = list(itertools.combinations(range(6), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    diffc = Counter()
    examples = []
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
                    if z in (e[0], e[1]) or deg[z] < 3:
                        continue
                    D = [ee for ee in E if z in ee]
                    nbrs = [q for ee in D for q in ee if q != z]
                    d = len(D)
                    if len(set(nbrs)) != d:
                        continue  # multi-edge via z, skip (not in this machine)
                    E1 = [ee for ee in E if z not in ee]
                    s0 = S0(E, e, n, g, a, b)
                    s1 = S0(E1, e, n, g, a, b)
                    if s0 is None:
                        continue
                    if s1 is None:
                        s1v = 0
                    else:
                        s1v = s1
                    stat["cases"] += 1
                    if s0 < s1v:
                        stat["VIOL"] += 1
                    # path replacements
                    perms = list(itertools.permutations(range(d)))
                    sp_vals = []
                    for pi in perms:
                        order = [nbrs[i] for i in pi]
                        pe = [(order[i], order[i + 1]) for i in range(d - 1)]
                        # avoid creating parallel edges
                        if any(pp in E1 or pp[::-1] in E1 for pp in pe):
                            sp_vals.append(None)
                            continue
                        Ep = E1 + pe
                        sp = S0(Ep, e, n, g, a, b)
                        sp_vals.append(sp)
                    # classify relation s0 ?= sp
                    non_none = [q for q in sp_vals if q is not None]
                    if non_none:
                        if all(q == s0 for q in non_none):
                            stat["all_perm_eq_s0"] += 1
                        elif max(non_none) == s0:
                            stat["some_perm_eq_s0"] += 1
                        elif min(non_none) >= s0:
                            stat["perms_ge_s0"] += 1
                        else:
                            stat["below"] += 1
                    s0s1 = s0 - s1v
                    for q in non_none:
                        diffc[(s0s1, q - s1v, q - s0)] += 1
                    if examples.__len__() < 8 and len(set(sp_vals) - {None}) > 0:
                        pass
    print("== R1413 deg>=3 elimination hunt, maxH=%d ==" % maxH)
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("== top (s0-s1, sp-s1, sp-s0) patterns ==")
    for kk, c in diffc.most_common(15):
        print("   ", kk, c)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    main(mh)
