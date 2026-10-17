# -*- coding: utf-8 -*-
"""
R1373c -- dump small-pattern buckets: pairs in S1/S2/S3/A/A' for pattern
analysis (looking for explicit bijections).

Usage: python research/r1373c_patterndump.py
"""
import sys

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import (build_case1, ftype_of, gtype_of)

n = 6
g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4


def classify(n, edges, mf, mg, g, a, b, u, v):
    ft = ftype_of(n, edges, mf, u, v, g, a, b)
    gt = gtype_of(n, edges, mg, g, a, b)
    return ft, gt


def dump(H, e, want=None, limit=3):
    entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
    bynu = {}
    for (nuH, mf, mg, V) in entries:
        bynu.setdefault(nuH, []).append((mf, mg, V))
    shown = 0
    for nu, items in sorted(bynu.items()):
        cats = {"S1": [], "S2": [], "S3": [], "A": [], "Ap": []}
        for (mf, mg, V) in items:
            ft, gt = classify(n, edges, mf, mg, g, a, b, e[0], e[1])
            if ft == "ab":
                cats["A"].append((mf, mg))
            if ft != "ux" and gt == "ab":
                cats["Ap"].append((mf, mg))
            if ft in ("ab", "sep") and gt == "gab":
                cats["S1"].append((mf, mg))
            if ft == "gab" and gt in ("ab", "sep"):
                cats["S2"].append((mf, mg))
            if ((ft == "ga" and gt == "gb") or
                    (ft == "gb" and gt == "ga")):
                cats["S3"].append((mf, mg))
        sig = tuple(len(cats[k]) for k in ("A", "Ap", "S1", "S2", "S3"))
        if want is not None and sig != want:
            continue
        if sum(sig) == 0 or sum(sig) > 12:
            continue
        shown += 1
        print(f"---- H={H} e={e} nu={nu} sig(A,Ap,S1,S2,S3)={sig}")
        for k, lst in cats.items():
            if lst:
                print(f"  {k}: ", [(f"f{hex(mf)}", f"G{hex(mg)}")
                                   for (mf, mg) in lst])
        if shown >= limit:
            return True
    return False


def main():
    tests = [
        ([(0, 2), (1, 3), (2, 4), (3, 4), (3, 5)], (4, 5)),
        ([(0, 2), (1, 3), (2, 4), (3, 4)], (3, 5)),
        ([(0, 1), (0, 4), (1, 4)], (4, 5)),
    ]
    # make H subsets of pairs among {0..4}; test a few e
    combos = [
        ([(0, 2), (2, 4), (1, 4)], (4, 5)),
        ([(0, 2), (2, 4), (1, 4), (0, 1)], (4, 5)),
        ([(0, 2), (2, 4), (1, 4), (0, 1), (1, 3)], (4, 5)),
    ]
    for H, e in combos:
        if dump(H, e):
            pass


if __name__ == "__main__":
    main()
