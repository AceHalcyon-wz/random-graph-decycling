# -*- coding: utf-8 -*-
"""
R1341-D -- monotonicity probe: is D_g(N) non-decreasing in w(g-y) for y not in {a,b}?

By R1341-A we may delete the edges ga, gb.  Then g's neighbour set M is disjoint
from {a,b}.  For each y in M, D is QUADRATIC in d := w(g-y):
    D(d) = c0 + c1*d + c2*d^2
Monotonicity on [0,inf)  <=>  c1 >= 0 and c2 >= 0.

If true for every y, then by adding the edges of M one at a time
    D_g(N) >= D_g(N with g isolated) = Zc(N-g) * Z(N-g) >= 0,
i.e. Level-3 (adjacent-pair Kahn, GAP-58) would follow.

Modes
  mon [nmax] [trials] : random graphs + random positive weights, report violations
  adv [nmax] [trials] : adversarial weights (spread 10^+-3, corner directions, D-132)
Usage: python research/r1341d_monotone.py mon 7 400
"""
import sys
import itertools
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import D_poly, lower_poly, psub


def eval_poly(P, ws):
    s = Fraction(0)
    m = len(ws)
    for e, c in P.items():
        t = Fraction(c)
        for i in range(m):
            for _ in range(e[i]):
                t *= ws[i]
        s += t
    return s


def random_graph(rnd, n, mmax):
    allp = list(itertools.combinations(range(n), 2))
    m = rnd.randint(1, min(mmax, len(allp)))
    return rnd.sample(allp, m)


def random_weights(rnd, m, mode):
    if mode == "mon":
        return [Fraction(rnd.randint(1, 12), rnd.randint(1, 12)) for _ in range(m)]
    # adversarial: powers with random exponent in [-3,3]
    out = []
    for _ in range(m):
        base = rnd.choice([Fraction(1, 1000), Fraction(1, 30), Fraction(1, 3),
                           Fraction(1), Fraction(3), Fraction(30), Fraction(1000)])
        out.append(base)
    return out


def probe(nmax=7, trials=400, mode="mon", seed=11, mmax=9):
    rnd = random.Random(seed)
    tot = bad1 = bad2 = 0
    worst = None
    for t in range(trials):
        n = rnd.randint(4, nmax)
        eset = random_graph(rnd, n, mmax)
        g, a, b = rnd.sample(range(n), 3)
        # delete ga, gb if present (legitimate by R1341-A)
        eset = [e for e in eset if not (g in e and (a in e or b in e))]
        if not eset:
            continue
        m = len(eset)
        gy = [i for i, e in enumerate(eset) if g in e]
        if not gy:
            continue
        for j in gy:
            tot += 1
            ws = random_weights(rnd, m, mode)
            D0 = eval_poly(D_poly(n, list(eset), g, a, b), ws[:j] + [Fraction(0)] + ws[j + 1:])
            D1 = eval_poly(D_poly(n, list(eset), g, a, b), ws[:j] + [Fraction(1)] + ws[j + 1:])
            D2 = eval_poly(D_poly(n, list(eset), g, a, b), ws[:j] + [Fraction(2)] + ws[j + 1:])
            A = D1 - D0
            B = D2 - D0
            c2 = (B - 2 * A) / 2
            c1 = A - c2
            if c1 < 0:
                bad1 += 1
            if c2 < 0:
                bad2 += 1
            if (c1 < 0 or c2 < 0) and worst is None:
                worst = (float(c1), float(c2), n, list(eset), (g, a, b), j, [str(x) for x in ws])
    print(f"[{mode}] {tot} (graph,g-y) probes: c1<0 in {bad1}, c2<0 in {bad2}")
    if worst:
        print("   first violation:", worst)
    return tot, bad1, bad2


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "mon"
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    if mode == "all":
        probe(nmax, trials, "mon")
        probe(nmax, trials, "adv")
    else:
        probe(nmax, trials, mode)
