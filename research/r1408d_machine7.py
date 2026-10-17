# -*- coding: utf-8 -*-
"""
R1408d -- n=7 machine + normalization pipeline (leaf stripping + degree-2
series contraction) for the support lemma (II).

Machine: vertices 0..6; marks: g=6, a=0, b=1, y1=2, y2=3, x=4, z=5 (free);
H = graph on {0,1,2,3,4,5} (all 15 pairs allowed); star = (6,2),(6,3);
ghost e = any non-edge (endpoints protected in reduction).

For each support E' (contains stars, admits a 2-forest split):
  * S0(E') computed exactly (all splits, both sides forests).
  * reduction to fixed point:
      - leaf z (deg 1, z not in protected = marks + {u,v}): strip  (record ratio)
      - deg-2 z (not protected, no parallel-edge creation): series contract
  * verify S0(original) >= S0(kernel) >= 0; collect kernel census.

Usage: python research/r1408d_machine7.py [maxH] [mode]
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


def degrees(E, n):
    d = {v: 0 for v in range(n)}
    for (uu, vv) in E:
        d[uu] += 1
        d[vv] += 1
    return d


def reduce_full(E, e, n, g, a, b, marks, rep):
    """Return (kernelE, log) with log = [(op, info)]."""
    E = list(E)
    log = []
    while True:
        prot = set(marks) | {e[0], e[1]}
        d = degrees(E, n)
        changed = False
        # leaf strip
        for v in range(n):
            if v in prot or d[v] != 1:
                continue
            E2 = [ee for ee in E if v not in ee]
            E = E2
            log.append(("leaf", v))
            changed = True
            break
        if changed:
            continue
        # deg-2 series contraction
        for v in range(n):
            if v in prot or d[v] != 2:
                continue
            inc = [ee for ee in E if v in ee]
            u_, w_ = [q for ee in inc for q in ee if q != v]
            if u_ == w_:
                continue
            if (u_, w_) in E or (w_, u_) in E:
                continue
            E = [ee for ee in E if v not in ee] + [(u_, w_)]
            log.append(("contract", v))
            changed = True
            break
        if not changed:
            break
    return E, log


def main(maxH=2, n=7, mode="census"):
    g, a, b, y1, y2, x, z = 6, 0, 1, 2, 3, 4, 5
    marks = (g, a, b, y1, y2)
    pairs = list(itertools.combinations(range(6), 2))   # {0..5}
    star = [(g, y1), (g, y2)]
    stat = Counter()
    kern_census = Counter()
    kern_val = {}
    step_viol = []
    leaf_viol = []
    conf = 0
    for maskH in range(1 << len(pairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [pairs[i] for i in range(len(pairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        e_s = [p for p in itertools.combinations(range(n), 2)
               if p not in Nedges]
        for e in e_s:
            allE = list(H) + list(star)
            m = len(allE)
            star_mask = 3 << (m - 2)
            for em in range(1 << m):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(m) if em >> i & 1]
                s0 = S0(E, e, n, g, a, b)
                if s0 is None:
                    continue
                conf += 1
                if s0 < 0:
                    stat["VIOLATION"] += 1
                # kernel
                EK, log = reduce_full(E, e, n, g, a, b, marks, None)
                sK = S0(EK, e, n, g, a, b)
                if sK is None:
                    sK = 0
                    stat["kernel_no_split"] += 1
                if sK < 0:
                    stat["KERNEL_VIOLATION"] += 1
                    if len(leaf_viol) < 10:
                        leaf_viol.append((tuple(E), tuple(EK), s0, sK))
                if s0 < sK:
                    stat["reduce_increase"] += 1
                    if len(step_viol) < 10:
                        step_viol.append((tuple(E), tuple(EK), s0, sK))
                kk = (len(EK), tuple(sorted(EK)))
                kern_census[kk] += 1
                kern_val[kk] = sK
                stat["hasleaf"] += 1 if any(op[0] == "leaf" for op in log) else 0
                stat["hascontr"] += 1 if any(op[0] == "contract" for op in log) else 0
                stat["identity"] += 1 if not log else 0
    print("== n=7 machine, normalization pipeline (maxH=%d) ==" % maxH)
    print("  supports =", conf)
    print("  S0<0 =", stat["VIOLATION"], " (kernel violations =", stat["KERNEL_VIOLATION"],
          ")")
    print("  reduction increases S0:", stat["reduce_increase"])
    print("  supports reduced (leaf/contract/identity):",
          stat["hasleaf"], stat["hascontr"], stat["identity"])
    print("== kernel census (|E'|, edges) : count : S0(ker) ==")
    for kk in sorted(kern_census, key=lambda z2: (z2[0], str(z2[1]))):
        print("   ", kk, kern_census[kk], " S0k=", kern_val[kk])
    for q in step_viol:
        print("   INCREASE:", q)
    for q in leaf_viol:
        print("   KERNEL NEG:", q)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    main(mh)
