# -*- coding: utf-8 -*-
"""
R1410 -- INDEPENDENT verification of the reduction chain at n=10.

Deliberately re-implements type computation and S0 from scratch (no import
from r1408d_machine7's computation path) to catch same-source bugs.

Machine: vertices 0..9; g=9, a=0, b=1, y1=2, y2=3, free {4..8};
star = (9,2),(9,3); ghost e = random non-edge; supports E' = H + star
(H random subset of pairs({0..8}) of size 3..6) admitting a 2-forest split.

Reduction loop with per-step inequality checks:
  deg-1 -> strip:  S0(E') == 2*S0(E'-pz)
  deg-2 -> contract: S0(E') >= S0(E'')
  deg>=3 -> delete:  S0(E') >= S0(R)
Kernel (no reducible vertex): check S0 >= 0.
Protected = {a,b,y1,y2,g} | {u,v}.

Usage: python research/r1410_verify_reduction.py [trials] [seed]
"""
import sys
import random
import itertools
from collections import Counter


def forest_masks(n, edges):
    """All masks whose edge set is a forest, by incremental DSU check."""
    res = []
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i, (uu, vv) in enumerate(edges):
            if mask >> i & 1:
                r1, r2 = find(uu), find(vv)
                if r1 == r2:
                    ok = False
                    break
                par[r1] = r2
        if ok:
            res.append(mask)
    return set(res)


def type_f(edges, mask, n, u, v, g, a, b):
    """phi: merge u,v then report (g,a,b) connection type; 'ux' if u~v."""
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


def type_g(edges, mask, n, g, a, b):
    """gamma: plain (g,a,b) connection type."""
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


TAB = {
    ("gab", "gab"): 0, ("gab", "ga"): 0, ("gab", "gb"): 0,
    ("gab", "ab"): 0, ("gab", "sep"): -1,
    ("ga", "gab"): 0, ("ga", "ga"): 0, ("ga", "gb"): 1,
    ("ga", "ab"): 1, ("ga", "sep"): 0,
    ("gb", "gab"): 0, ("gb", "ga"): 1, ("gb", "gb"): 0,
    ("gb", "ab"): 1, ("gb", "sep"): 0,
    ("ab", "gab"): 0, ("ab", "ga"): 1, ("ab", "gb"): 1,
    ("ab", "ab"): 2, ("ab", "sep"): 1,
    ("sep", "gab"): -1, ("sep", "ga"): 0, ("sep", "gb"): 0,
    ("sep", "ab"): 1, ("sep", "sep"): 0,
}


def S0(E, e, n, g, a, b):
    """Support sum: all 2-forest splits of E, T(phi_A, gamma_{E\\A})."""
    fs = forest_masks(n, E)
    k = len(E)
    full = (1 << k) - 1
    s = 0
    any_ = False
    for am in fs:
        if (full ^ am) in fs:
            any_ = True
            ft = type_f(E, am, n, e[0], e[1], g, a, b)
            gt = type_g(E, full ^ am, n, g, a, b)
            s += 0 if ft == "ux" else TAB[(ft, gt)]
    return s if any_ else None


def degrees(E, n):
    d = {v: 0 for v in range(n)}
    for (uu, vv) in E:
        d[uu] += 1
        d[vv] += 1
    return d


def main(trials=200, seed=1410):
    n = 10
    g, a, b, y1, y2 = 9, 0, 1, 2, 3
    star = [(g, y1), (g, y2)]
    marks = (g, a, b, y1, y2)
    rnd = random.Random(seed)
    allpairs = list(itertools.combinations(range(9), 2))   # {0..8}
    stat = Counter()
    for t in range(trials):
        mh = rnd.randint(3, 6)
        H = rnd.sample(allpairs, mh)
        E = list(H) + list(star)
        # pick ghost e
        cand = [p for p in itertools.combinations(range(n), 2)
                if p not in set(H) | set(star)]
        e = rnd.choice(cand)
        prot = set(marks) | {e[0], e[1]}
        s0 = S0(E, e, n, g, a, b)
        if s0 is None:
            stat["no_split"] += 1
            continue
        stat["supports"] += 1
        if s0 < 0:
            stat["VIOLATION_S0"] += 1
            print("S0<0!", E, e, s0)
            continue
        # reduction chain with per-step checks
        cur = list(E)
        ok_all = True
        while True:
            d = degrees(cur, n)
            moved = False
            for vv in range(n):
                if vv in prot or d[vv] == 0:
                    continue
                s_cur = S0(cur, e, n, g, a, b)
                if s_cur is None:
                    s_cur = 0
                if d[vv] == 1:
                    E2 = [ee for ee in cur if vv not in ee]
                    s2 = S0(E2, e, n, g, a, b)
                    if s2 is None:
                        s2 = 0
                    if s_cur != 2 * s2:
                        stat["STRIP_FAIL"] += 1
                        ok_all = False
                        break
                    cur = E2
                    moved = True
                    stat["steps_leaf"] += 1
                elif d[vv] == 2:
                    inc = [ee for ee in cur if vv in ee]
                    nb = [q for ee in inc for q in ee if q != vv]
                    if len(set(nb)) != 2 or tuple(nb) in cur or tuple(nb[::-1]) in cur:
                        continue                      # skip (parallel edge)
                    E2 = [ee for ee in cur if vv not in ee] + [tuple(nb)]
                    s2 = S0(E2, e, n, g, a, b)
                    if s2 is None:
                        s2 = 0
                    if s_cur < s2:
                        stat["CONTRACT_FAIL"] += 1
                        ok_all = False
                        break
                    cur = E2
                    moved = True
                    stat["steps_contract"] += 1
                else:
                    E2 = [ee for ee in cur if vv not in ee]
                    s2 = S0(E2, e, n, g, a, b)
                    if s2 is None:
                        s2 = 0
                    if s_cur < s2:
                        stat["DELETE_FAIL"] += 1
                        ok_all = False
                        break
                    cur = E2
                    moved = True
                    stat["steps_delete"] += 1
                break
            if not moved:
                break
        if ok_all:
            sk = S0(cur, e, n, g, a, b)
            if sk is None:
                sk = 0
            if sk < 0:
                stat["KERNEL_NEG"] += 1
            else:
                stat["chain_ok"] += 1
    print("== R1410 independent n=10 reduction-chain verification ==")
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1410
    main(tr, sd)
