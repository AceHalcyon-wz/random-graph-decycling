# -*- coding: utf-8 -*-
"""
R1371c -- debug the pair-level formula
    V =?= -(p_f - p_G)(q_f - q_G) + ab_f + ab_G
for ux(f)=1 pairs (p=[g!~a], q=[g!~b], ab=[type=ab]), and the bucket
identity  sum V == 2A - C  with C = sum (dp)(dq), A = #(f-ab).

Usage: python research/r1371c_pairformula.py
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1371_case1_kernel import (build_case1, ftype_of, gtype_of)


def main():
    rnd = random.Random(1)
    n = 7
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    H = [(0, 2), (1, 5), (2, 4), (3, 4)]
    e = (3, 5)
    entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
    print("entry count:", len(entries))
    # pair-level check on the whole config
    bad = 0
    for (nuH, mf, mg, V) in entries:
        ft = ftype_of(n, edges, mf, e[0], e[1], g, a, b)
        gt = gtype_of(n, edges, mg, g, a, b)

        def pqab(t):
            if t == "gab":
                return (0, 0, 0)
            if t == "ga":
                return (0, 1, 0)
            if t == "gb":
                return (1, 0, 0)
            if t == "ab":
                return (1, 1, 1)
            if t == "sep":
                return (1, 1, 0)
            return None
        if ft == "ux":
            if V != 0:
                bad += 1
                print("ux pair with V!=0:", mf, mg, V)
            continue
        p_f, q_f, ab_f = pqab(ft)
        p_G, q_G, ab_G = pqab(gt)
        F = -(p_f - p_G) * (q_f - q_G) + ab_f + ab_G
        if V != F:
            bad += 1
            if bad <= 6:
                print("PAIR-FORMULA FAIL:", ft, gt, "V=", V, "F=", F,
                      "masks", mf, mg)
    print("pair formula mismatches:", bad)
    # bucket identity
    bynu = {}
    for (nuH, mf, mg, V) in entries:
        bynu.setdefault(nuH, []).append((mf, mg, V))
    for nu, items in sorted(bynu.items()):
        s = sum(V for (_, _, V) in items)
        A_ = S1_ = S2_ = S3_ = Ap = 0
        for (mf, mg, V) in items:
            ft = ftype_of(n, edges, mf, e[0], e[1], g, a, b)
            gt = gtype_of(n, edges, mg, g, a, b)
            if ft == "ab":
                A_ += 1
            if ft in ("ab", "sep") and gt == "gab":
                S1_ += 1
            if ft == "gab" and gt in ("ab", "sep"):
                S2_ += 1
            if (ft == "gb" and gt == "ga") or (ft == "ga" and gt == "gb"):
                S3_ += 1
            if ft != "ux" and gt == "ab":
                Ap += 1
        if s == 0 and A_ == 0 and S1_ == 0:
            continue
        print(f"nu={nu} sumV={s} A={A_} Aprime={Ap} S1={S1_} S2={S2_} "
              f"S3={S3_}"
              f"  [A+Ap+S3-(S1+S2)={A_ + Ap + S3_ - S1_ - S2_}]")


if __name__ == "__main__":
    main()
