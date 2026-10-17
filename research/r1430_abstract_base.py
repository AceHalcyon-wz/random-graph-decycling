# -*- coding: utf-8 -*-
"""
R1430 -- COMPLETE abstract verification of the base 4-cell lemma.

Key observation: for the base (all-2) bucket, all four cell values v1..v4
are functions of the partition pi of the seven labels
{g, a, b, u, v, y1, y2} induced by the S-components (forest S), because
  * type_g(x) = connectivity of {g,a,b} in a star-augmented forest,
  * type_f(x) = same after additionally merging comp(u), comp(v),
  * validity of each pattern = forestness of S + star-subset, again a
    partition predicate (merge-closure loops).
No other data (extra vertices, edge multiplicities) enters. Hence base >= 0
for ALL forests S in ALL configurations iff it holds for all 877 partitions
of the 7 labels.  This script enumerates them exhaustively.

Also checks (as corollaries):
  (L1) both split cells valid: v3<0 => v3+v4==0 (and mirror);
  (L2) all four cells valid: v1+v2<0 => base==0.

Usage: python research/r1430_abstract_base.py
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")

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

# labels: 0=g, 1=a, 2=b, 3=u, 4=v, 5=y1, 6=y2


def partitions(n):
    """Restricted growth strings: all set partitions of [n]."""
    a = [0] * n

    def rec(i, mx):
        if i == n:
            yield tuple(a)
            return
        for c in range(mx + 2):
            a[i] = c
            yield from rec(i + 1, max(mx, c))
    yield from rec(0, -1)


def merge_classes(cls, x, y):
    """merge two classes; returns False if x==y (would close a cycle)."""
    if cls[x] == cls[y]:
        return None
    cx, cy = cls[x], cls[y]
    return tuple(cy if c == cx else c for c in cls)


def type_g(cls):
    g, a, b = cls[0], cls[1], cls[2]
    gab = g == a
    gbb = g == b
    abb = a == b
    if gab and gbb:
        return "gab"
    if gab:
        return "ga"
    if gbb:
        return "gb"
    if abb:
        return "ab"
    return "sep"


def type_f(cls, u, v):
    if cls[u] == cls[v]:
        return "ux"
    cls2 = merge_classes(cls, u, v)
    return type_g(cls2)


def cell_value(pi, A):
    """value of pattern: f-side gets stars A, G-side gets complement."""
    # forestness of S + A
    cls = list(pi)
    for si in A:
        m = merge_classes(tuple(cls), 0, 5 + si)   # g with y_{si+1}
        if m is None:
            return None                             # not a forest
        cls = list(m)
    clsF = tuple(cls)
    cls = list(pi)
    for si in (0, 1):
        if si not in A:
            m = merge_classes(tuple(cls), 0, 5 + si)
            if m is None:
                return None
            cls = list(m)
    clsG = tuple(cls)
    ft = type_f(clsF, 3, 4)
    gt = type_g(clsG)
    return 0 if ft == "ux" else TAB[(ft, gt)], ft, gt


def main():
    stat = Counter()
    minbase = 10 ** 9
    neg = []
    l1_bad = l2_bad = 0
    dist = Counter()
    for pi in partitions(7):
        stat["partitions"] += 1
        vals = {}
        typs = {}
        for A in [(0, 1), (), (0,), (1,)]:
            r = cell_value(pi, A)
            vals[A] = None if r is None else r[0]
            typs[A] = None if r is None else (r[1], r[2])
        v1 = vals[(0, 1)]
        v2 = vals[()]
        v3 = vals[(0,)]          # f gets s1, G gets s2
        v4 = vals[(1,)]          # f gets s2, G gets s1
        active = [v for v in (v1, v2, v3, v4) if v is not None]
        # standard case: v1,v2 both defined iff ST forest
        if v1 is not None and v2 is not None:
            # full-forest case: v3, v4 also defined (subsets of a forest)
            base = v1 + v2 + v3 + v4
            dist[base] += 1
            if base < minbase:
                minbase = base
            if base < 0:
                neg.append((pi, v1, v2, v3, v4, typs))
            # (L2)
            if v1 + v2 < 0 and base != 0:
                l2_bad += 1
                print("L2 BAD", pi, v1, v2, v3, v4)
            # (L1)
            if v3 < 0 and v3 + v4 != 0:
                l1_bad += 1
                print("L1 BAD v3", pi, v3, v4)
            if v4 < 0 and v3 + v4 != 0:
                l1_bad += 1
                print("L1 BAD v4", pi, v3, v4)
        else:
            # non-full-forest case: only split cells possible
            base = sum(v for v in (v3, v4) if v is not None)
            dist[base] += 1
            if base < minbase:
                minbase = base
            if base < 0:
                neg.append((pi, None, None, v3, v4, typs))
    print("== R1430 abstract base lemma ==")
    print("   partitions:", stat["partitions"])
    print("   min base:", minbase)
    print("   negatives:", len(neg))
    for x in neg[:10]:
        print("   NEG", x)
    print("   base distribution:", dict(sorted(dist.items())))
    print("   L1 violations:", l1_bad)
    print("   L2 violations:", l2_bad)


if __name__ == "__main__":
    main()
