# -*- coding: utf-8 -*-
"""
R1342-B -- numeric test of the c1-monotonicity pivot:

  c1(N; y1) := [d_{y1}] D_g   (linear coefficient, as a function of d_{y2} etc.)
  claim: c1(N; y1)  >=  c1(N - gy2; y1)   for every other extra edge gy2,
  at every positive weight point.

If true, by |M|-induction:  c1(N) >= c1(N with all other d = 0)
                          = 2 Z(H) II_{y1}(H)  >= 0      (|M|=1 case),
which closes per-edge monotonicity (c1 >= 0, c2 >= 0 by K-3), hence Level-3.

This script checks the pivot VALUE-wise at random points using the FIXED dict
engine.

Usage: python research/r1342b_c1_monotone.py exh 5
"""
import sys
import itertools
import random
from collections import Counter
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def eval_poly(P, ws):
    s = Fraction(0)
    for e, c in P.items():
        t = Fraction(c)
        for i, ex in enumerate(e):
            if ex:
                t *= Fraction(ws[i]) ** ex
        s += t
    return s


def c1_of(Dg, mH, d2v, xs):
    """evaluate c1 = linear-in-d_y1 coefficient at (xs, d_y2=d2v)."""
    # keys: (H..., d1, d2); c1 = sum over d1==1 slice, drop the d1 slot
    s = Fraction(0)
    for e, c in Dg.items():
        if e[mH] == 1:
            t = Fraction(c)
            for i, ex in enumerate(e[:mH]):
                if ex:
                    t *= Fraction(xs[i]) ** ex
            t *= Fraction(d2v) ** e[mH + 1]
            s += t
    return s


def check(n, H_edges, g, a, b, y1, y2, rnd, trials=3):
    mH = len(H_edges)
    Dg, _ = Dg_poly(n, H_edges, g, a, b, [y1, y2])
    ok = True
    for _ in range(trials):
        xs = [rnd.randint(1, 9) for _ in range(mH)]
        d2v = Fraction(rnd.randint(1, 9), rnd.randint(1, 4))
        v1 = c1_of(Dg, mH, d2v, xs)
        v0 = c1_of(Dg, mH, 0, xs)
        if v1 < v0:
            ok = False
            break
    return ok


def mode_exh(nmax=5, seed=43):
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
                        ok = check(n, list(eset), g, a, b, y1, y2, rnd)
                        stat[ok] += 1
                        if not ok and len(fails) < 8:
                            fails.append((n, eset, (g, a, b, y1, y2)))
    print("c1-monotone pivot:", dict(stat))
    for f in fails:
        print("VIOLATION:", f)
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
