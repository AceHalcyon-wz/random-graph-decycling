"""
R1270d. Decisive test of the "choose a good g" del-contr induction.

Induction that would prove X <= 0 for ALL two-terminal networks (hence Kahn, via
R1269) and needs only:  for every N and every edge e there EXISTS g != e with
C_{N,g,e} <= 0.  (Then X(N,e) = X(N-g,e) + w_g C + w_g^2 X(N/g,e) <= 0 by IH.)
Since Kahn is open this must FAIL somewhere; we hunt for (N, e) with
min_{g != e} C_{N,g,e} > 0.  Exact Fractions.  ASCII only (D-79).
"""
import sys
import random
from fractions import Fraction
sys.path.insert(0, '.')
from research.r1265_one_edge_sp import build, rand_tree, X_of_graph
from research.r1269_equiv import is_sp2
from research.r1270c_find_Cpos import Cval


def minC(n, E, W, a, b, ie):
    best = None
    for ig in range(len(E)):
        if ig == ie:
            continue
        C = Cval(n, E, W, a, b, ie, ig)
        if C is None:
            continue
        if best is None or C < best:
            best = C
    return best


def main():
    rng = random.Random(20261101)

    def wk():
        return Fraction(rng.randint(1, 9), rng.randint(1, 5))

    found = 0
    tried_e = 0
    ex = []
    # Part 1: SP + 1 edge
    for _ in range(120):
        m0 = rng.randint(4, 8)
        n, E0, W0, (a, b) = build(rand_tree(rng, m0, wk))
        u, v = rng.sample(range(n), 2)
        g = (u, v) if u < v else (v, u)
        E = list(E0) + [g]
        ig = len(E) - 1
        W = list(W0) + [Fraction(rng.randint(1, 9), rng.randint(1, 5))]
        if is_sp2(E, a, b):
            continue
        for ie in range(len(E)):
            if ie == ig:
                continue
            tried_e += 1
            mc = minC(n, E, W, a, b, ie)
            if mc is not None and mc > 0:
                found += 1
                if len(ex) < 6:
                    ex.append(("SP+1", n, E, a, b, E[ie], str(mc)))
    print("Part 1 (SP+1 edge): e-tests=%d   with min_g C > 0 : %d"
          % (tried_e, found), flush=True)

    # Part 2: general random graphs
    found2 = 0
    tried2 = 0
    ex2 = []
    trials = 0
    while tried2 < 400 and trials < 40000:
        trials += 1
        n = rng.randint(5, 9)
        es = set()
        for u in range(n):
            for v in range(u + 1, n):
                if rng.random() < 0.4:
                    es.add((u, v))
        E = sorted(es)
        m = len(E)
        if m < 4 or m > 9:
            continue
        a, b = rng.sample(range(n), 2)
        W = [Fraction(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(m)]
        for ie in range(m):
            tried2 += 1
            mc = minC(n, E, W, a, b, ie)
            if mc is not None and mc > 0:
                found2 += 1
                if len(ex2) < 6:
                    ex2.append((n, E, a, b, E[ie], str(mc)))
    print("Part 2 (general): e-tests=%d   with min_g C > 0 : %d"
          % (tried2, found2), flush=True)
    print("COUNTEREXAMPLES to the 'good-g' induction:", flush=True)
    for e in ex + ex2:
        print("   ", e, flush=True)


if __name__ == "__main__":
    main()
