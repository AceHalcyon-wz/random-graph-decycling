# -*- coding: utf-8 -*-
"""
R1341-C -- structural probes for D_g(N) (Level-3 difference).

P1: is D_g independent of the weights of the edges g-a and g-b  (when present)?
P2: is D_g coefficientwise non-decreasing in every edge weight?
P3: D_g - Zc(N-g)*Z(N-g)  coefficientwise >= 0   (sampled larger graphs)
Usage: python research/r1341c_level3_struct.py p1 6 7
       python research/r1341c_level3_struct.py p2 6 7
       python research/r1341c_level3_struct.py p3 6 8 400
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from fractions import Fraction

from r1341b_level3_lowerbound import (D_poly, lower_poly, psub, forests, comps)


def mode_p1(nmax=6, mmax=7, trials=None, seed=1):
    """Does D depend on w(g-a) / w(g-b)?"""
    rnd = random.Random(seed)
    tested = dep = 0
    examples = []
    for n in range(3, nmax + 1):
        allpairs = list(itertools.combinations(range(n), 2))
        for m in range(2, min(mmax, len(allpairs)) + 1):
            for eset in itertools.combinations(allpairs, m):
                if m >= 6 and rnd.random() > 0.3:
                    continue
                for g in range(n):
                    for a, b in itertools.combinations([v for v in range(n) if v != g], 2):
                        ia = eset.index((min(g, a), max(g, a))) if (min(g, a), max(g, a)) in eset else None
                        ib = eset.index((min(g, b), max(g, b))) if (min(g, b), max(g, b)) in eset else None
                        if ia is None and ib is None:
                            continue
                        tested += 1
                        D = D_poly(n, list(eset), g, a, b)
                        bad = False
                        for i in (ia, ib):
                            if i is None:
                                continue
                            for e, c in D.items():
                                if e[i] != 0:
                                    bad = True
                                    break
                            if bad:
                                break
                        if bad:
                            dep += 1
                            if len(examples) < 5:
                                examples.append((n, list(eset), (g, a, b)))
    print(f"p1: {tested} configs tested, {dep} where D DOES depend on w(ga)/w(gb)")
    for ex in examples:
        print("   ex:", ex)
    return tested, dep


def mode_p2(nmax=6, mmax=7, seed=2):
    """Is every coefficient of D non-negative (=> monotone in every weight)?"""
    rnd = random.Random(seed)
    tot = neg = 0
    worst = None
    for n in range(3, nmax + 1):
        allpairs = list(itertools.combinations(range(n), 2))
        for m in range(1, min(mmax, len(allpairs)) + 1):
            for eset in itertools.combinations(allpairs, m):
                if m >= 6 and rnd.random() > 0.3:
                    continue
                for g, a, b in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    tot += 1
                    D = D_poly(n, list(eset), g, a, b)
                    if D:
                        mn = min(D.values())
                        if mn < 0:
                            neg += 1
                            if worst is None or mn < worst[0]:
                                worst = (mn, n, list(eset), (g, a, b))
    print(f"p2: {tot} configs, {neg} with a negative coefficient of D")
    if worst:
        print("   worst:", worst)
    return tot, neg


def mode_p3(nmax=7, mmax=9, trials=300, seed=3):
    """D - Zc*Z(N-g) coefficientwise >= 0 on sampled larger graphs."""
    rnd = random.Random(seed)
    tot = neg = 0
    worst = None
    for t in range(trials):
        n = rnd.randint(4, nmax)
        allpairs = list(itertools.combinations(range(n), 2))
        m = rnd.randint(2, min(mmax, len(allpairs)))
        eset = rnd.sample(allpairs, m)
        g, a, b = rnd.sample(range(n), 3)
        tot += 1
        D = D_poly(n, list(eset), g, a, b)
        L = lower_poly(n, list(eset), g, a, b)
        R = psub(D, L)
        if R:
            mn = min(R.values())
            if mn < 0:
                neg += 1
                if worst is None or mn < worst[0]:
                    worst = (mn, n, list(eset), (g, a, b))
    print(f"p3: {tot} sampled configs (n<= {nmax}), {neg} with negative coefficient")
    if worst:
        print("   worst:", worst)
    return tot, neg


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "p1"
    a = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    b = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    c = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    if mode == "p1":
        mode_p1(a, b)
    elif mode == "p2":
        mode_p2(a, b)
    elif mode == "p3":
        mode_p3(a, b, c)
    elif mode == "all":
        mode_p1(6, 7)
        mode_p2(6, 7)
        mode_p3(7, 9, 300)
