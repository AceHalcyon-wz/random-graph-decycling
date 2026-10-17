# -*- coding: utf-8 -*-
"""
R1345-A -- anatomy of the TIGHTEST configurations for  A >= 0.

A = A1^(y1)A2^(y2) + A1^(y2)A2^(y1) - Z_H(S^(y1)+S^(y2))     (value form)

Normalise by Z_H^2 -> probability form:
  a := P(A1^y1), b := P(A1^y2), c := P(A2^y1), d := P(A2^y2), s1, s2.
  A/Z^2 = a*d + b*c - s1 - s2;   delta-prod = (a-b)(d-c).

Facts: (i) D_yi >= 0 gives  a*c >= s1  and  b*d >= s2  (independent D's),
       hence  A/Z^2 >= (a-b)(d-c) = delta-prod   [FREE lower bound].
(ii) delta-prod >= 0 cases are free; hard cases have delta-prod < 0.

Report the smallest A/Z^2 configurations and their probability profiles.

Usage: python research/r1345a_spectrum.py exh 5
"""
import sys
import itertools
import random
from collections import Counter
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import build


def ev(P, W):
    s = Fraction(0)
    for e, c in P.items():
        t = Fraction(c)
        for i, ex in enumerate(e):
            if ex:
                t *= W[i] ** ex
        s += t
    return s


def profile(n, H, a, b, y1, y2, wH):
    out1 = build(n, H, y1, a, b)
    out2 = build(n, H, y2, a, b)
    S1, Ta1, Tb1, P1, J1, Z1 = out1
    S2, Ta2, Tb2, P2, J2, Z2 = out2
    A1a = ev(S1, wH) + ev(Ta1, wH) + ev(P1, wH)
    A2a = ev(S1, wH) + ev(Tb1, wH) + ev(P1, wH)
    A1b = ev(S2, wH) + ev(Ta2, wH) + ev(P2, wH)
    A2b = ev(S2, wH) + ev(Tb2, wH) + ev(P2, wH)
    s1 = ev(S1, wH)
    s2 = ev(S2, wH)
    Zh = ev(Z1, wH)
    return A1a / Zh, A1b / Zh, A2a / Zh, A2b / Zh, s1 / Zh, s2 / Zh


def mode_exh(nmax=5, seed=71, topk=15):
    rnd = random.Random(seed)
    best = []  # (A/Z^2, details)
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
                        wH = [Fraction(rnd.randint(1, 9)) for _ in range(m)]
                        al, be, ga, et, s1, s2 = profile(
                            n, list(eset), a, b, y1, y2, wH)
                        val = al * et + be * ga - s1 - s2
                        dprod = (al - be) * (et - ga)
                        best.append((val, dprod, al, be, ga, et, s1, s2,
                                     n, tuple(eset), (a, b, y1, y2)))
    best.sort(key=lambda t: t[0])
    print("=== smallest A/Z^2 ===")
    for t in best[:topk]:
        print(f"  A={float(t[0]):.4f} dprod={float(t[1]):+.4f} "
              f"a={float(t[2]):.3f} b={float(t[3]):.3f} c={float(t[4]):.3f} "
              f"d={float(t[5]):.3f} s1={float(t[6]):.3f} s2={float(t[7]):.3f} "
              f"| n={t[8]} E={t[9]} marks={t[10]}")
    # count how many configurations have delta-prod < 0
    neg = sum(1 for t in best if t[1] < 0)
    print(f"total={len(best)} delta-prod<0 in {neg} "
          f"({100.0*neg/len(best):.1f}%)")
    # in delta-prod<0 subgroup, minimal A
    hard = [t for t in best if t[1] < 0]
    hard.sort(key=lambda t: t[0])
    print("=== smallest A/Z^2 among delta-prod<0 (hard cases) ===")
    for t in hard[:10]:
        print(f"  A={float(t[0]):.4f} dprod={float(t[1]):+.4f} "
              f"a={float(t[2]):.3f} b={float(t[3]):.3f} c={float(t[4]):.3f} "
              f"d={float(t[5]):.3f} s1={float(t[6]):.3f} s2={float(t[7]):.3f} "
              f"| n={t[8]} E={t[9]} marks={t[10]}")


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
