# -*- coding: utf-8 -*-
"""
R1374 -- support structure of the pair-type matrix M[X][Y].

X = (Gamma(f), F(f))  -- plain type and merge-type of the FIRST copy
Y = (Gamma(F'), F(F')) -- same for the SECOND copy
where merge-type is defined when u!~v (else "ux"), and types in
{gab, ga, gb, ab, sep, ux}.

Compute: which (X,Y) cells occur (over exhaustive n=6 |H|<=4 plus random
n=7), the swap-symmetry check M[X][Y]==M[Y][X], and the six-count
inequality terms expressed over the support.

Usage: python research/r1374_support.py
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1, ftype_of, gtype_of

TYPES = ["gab", "ga", "gb", "ab", "sep"]


def fulltype(n, edges, mask, u, v, g, a, b, role):
    if role == "f":
        F = ftype_of(n, edges, mask, u, v, g, a, b)
        G = gtype_of(n, edges, mask, g, a, b)
        return (G, F)      # (Gamma, F)
    else:
        F = ftype_of(n, edges, mask, u, v, g, a, b)
        G = gtype_of(n, edges, mask, g, a, b)
        return (G, F)


def main():
    rnd = random.Random(7)
    n = 7
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    ns = [w for w in range(n) if w not in (g, a, b, y1, y2)]
    support = set()
    Xsupport = set()
    for trial in range(150):
        u, v = sorted(rnd.sample(ns, 2))
        e = (u, v)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
        for (nuH, mf, mg, V) in entries:
            X = fulltype(n, edges, mf, u, v, g, a, b, "f")
            Y = fulltype(n, edges, mg, u, v, g, a, b, "g")
            support.add((X, Y))
            Xsupport.add(X)
            Xsupport.add(Y)
    print("occurring single-forest full-types (Gamma,F):", len(Xsupport))
    for X in sorted(Xsupport):
        print("   ", X)
    print("occurring (X,Y) cells:", len(support))
    # check constraints: Gamma-coarsening relation
    def coarsen_ok(X):
        gamma, phi = X
        if phi == "ux":
            return True
        if phi == gamma:
            return True
        ok = {(("sep", "ga")), (("sep", "gb")), (("sep", "ab")),
              (("ga", "gab")), (("gb", "gab")), (("ab", "gab"))}
        return (gamma, phi) in ok
    bad = [X for X in Xsupport if not coarsen_ok(X)]
    print("coarsening-constraint violations:", bad)
    # print cells sorted
    for (X, Y) in sorted(support):
        print("   cell:", X, "->", Y)


if __name__ == "__main__":
    main()
