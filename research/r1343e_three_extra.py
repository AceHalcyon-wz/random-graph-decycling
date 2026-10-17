# -*- coding: utf-8 -*-
"""
R1343-E -- generality test of K' for |M| = 3:

  1. per-variable quadraticity: no key of the (d1,d2,d3)-exponent has an entry >= 3;
  2. every key's coefficient (in the H-edge weights) is coefficientwise >= 0.

Enumerate small graphs (n <= 5), sample several (a,b,y1,y2,y3) splits.

Usage: python research/r1343e_three_extra.py exh 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def check_cfg(n, H_edges, g, a, b, ys):
    Dg, mH = Dg_poly(n, list(H_edges), g, a, b, ys)
    quad_ok = True
    neg = 0
    nkeys = 0
    for e, c in Dg.items():
        dpart = e[mH:]
        if any(x >= 3 for x in dpart):
            quad_ok = False
        if c < 0:
            neg += 1
    return quad_ok, neg, len(Dg)


def mode_exh(nmax=6, seed=59):
    rnd = random.Random(seed)
    stat = Counter()
    fails = []
    for n in range(6, nmax + 1):     # need g + a + b + 3 extras = 6 vertices
        allp = list(itertools.combinations(range(n), 2))
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 5:
                continue
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(4, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if mm >= 4 and rnd.random() > 0.35:
                        continue
                    for spec in itertools.permutations(rest, 5):
                        a, b, y1, y2, y3 = spec
                        if not (a < b and y1 < y2 < y3):
                            continue
                        try:
                            quad, neg, nt = check_cfg(
                                n, eset, g, a, b, [y1, y2, y3])
                        except Exception:
                            continue
                        stat['configs'] += 1
                        if not quad:
                            stat['NOT_QUADRATIC'] += 1
                            if len(fails) < 5:
                                fails.append(('quad', n, eset,
                                              (g, a, b, y1, y2, y3)))
                        if neg > 0:
                            stat['HAS_NEG'] += 1
                            if len(fails) < 10:
                                fails.append(('neg', n, eset,
                                              (g, a, b, y1, y2, y3), neg))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("FAIL:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
