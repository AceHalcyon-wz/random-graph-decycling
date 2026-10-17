# -*- coding: utf-8 -*-
"""
R1341-R -- test conjecture G-1:

  If y in M is a CUT VERTEX of H = N - g (deleting y disconnects H more than
  it already is), then D_g does NOT depend on w(gy).

Equivalently: all d-dependence of D_g comes from extra neighbours that lie in
the "2-connected core" of H.

Usage: python research/r1341r_cutvertex.py exh 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def is_cut_vertex(n, edges, v):
    """v has a neighbour and H - v has strictly more components than H."""
    nbrs = set()
    for (u, w) in edges:
        if u == v:
            nbrs.add(w)
        elif w == v:
            nbrs.add(u)
    if not nbrs:
        return False

    def ncomp(skip=None):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for (u, w) in edges:
            if u == skip or w == skip:
                continue
            ru, rv = find(u), find(w)
            if ru != rv:
                par[ru] = rv
        seen = set()
        for x in range(n):
            if x == skip:
                continue
            seen.add(find(x))
        return len(seen)

    return ncomp(v) > ncomp(None)


def mode_exh(nmax=5, seed=29):
    rnd = random.Random(seed)
    stat = Counter()
    fails = []
    for n in range(4, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for m in range(1, min(7, len(free)) + 1):
                for eset in itertools.combinations(free, m):
                    if m >= 6 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        cut = is_cut_vertex(n, list(eset), y1)
                        Dg, mH = Dg_poly(n, list(eset), g, a, b, [y1, y2])
                        dep = any(e[mH] != 0 for e in Dg)
                        stat[(cut, dep)] += 1
                        if cut and dep and len(fails) < 6:
                            fails.append((n, eset, (g, a, b, y1, y2)))
                        if (not cut) and (not dep) and len(fails) < 12:
                            # also record: non-cut vertex with NO dependence
                            fails.append(("nocut-nodep", n, eset,
                                          (g, a, b, y1, y2)))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("REC:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
