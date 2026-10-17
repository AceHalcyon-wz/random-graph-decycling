"""
R1263. Value-level test of the ONE-EDGE conditional monotonicity

    X(N,e) = A^1 B^0 - A^0 B^1 = Z^0 Z^1 (p1 - p0)  >= 0   at positive weights,

where p_s = P(a NOT~ b | e-incidence = s) under the weighted forest measure of the
two-terminal network N (terminals a,b; weights of the edges other than e, with
w_e := 1).  By R1262 this is exactly the cross-case equivalent of the SP claim
(Delta_G = X(N1,e) X(N2,f) when a 2-cut separates e and f, which R1261b showed is
EVERY stuck pair).  Note X is NOT coefficientwise nonnegative (R1262b), so this is
a genuinely value-level statement and a candidate for a direct analytic proof.

Exact Fractions; ASCII only (D-79).
"""
import sys
from fractions import Fraction
import random, itertools
sys.path.insert(0, '.')
from research.r1262_cross_factor import one_edge_data
from research.r1251_sp_conjecture import gen_sp


def Xval(n, edges, wlist, a, b, ie):
    A0, A1, B0, B1 = one_edge_data(n, edges, wlist, a, b, ie)
    return A1 * B0 - A0 * B1


def main():
    rng = random.Random(20261020)
    tot = neg = zero = 0
    ex = []
    trials = 0
    while tot < 600 and trials < 4000:
        trials += 1
        n, edges = gen_sp(rng.randrange(3, 9), rng)
        if len(edges) > 10:
            continue
        # several positive weight vectors (uniform and geometric)
        for mode in range(3):
            if mode == 0:
                W = [Fraction(rng.randint(1, 20), rng.randint(1, 20)) for _ in edges]
            elif mode == 1:
                t = Fraction(rng.choice([1, 2, 3, 5]), rng.choice([1, 2]))
                W = [t ** (i % 4) for i in range(len(edges))]
            else:
                W = [Fraction(1, 1)] * len(edges)
            for ie in range(len(edges)):
                x = Xval(n, edges, W, 0, 1, ie)
                tot += 1
                if x < 0:
                    neg += 1
                    if len(ex) < 8:
                        ex.append((n, edges, edges[ie], str(x), mode))
                elif x == 0:
                    zero += 1
    print("SP two-terminal: (network,edge,weightvector) cases = %d" % tot, flush=True)
    print("  X < 0 : %d   (counterexamples to the one-edge monotonicity)" % neg,
          flush=True)
    print("  X = 0 : %d" % zero, flush=True)
    for e in ex:
        print("   X<0:", e, flush=True)

    # non-SP control
    cneg = ctot = 0
    bases = {
        "K4": [(i, j) for i in range(4) for j in range(i + 1, 4)],
        "K5": [(i, j) for i in range(5) for j in range(i + 1, 5)],
        "K33": [(i, 3 + j) for i in range(3) for j in range(3)],
    }
    for name, E0 in bases.items():
        for t in range(30):
            es = list(E0)
            n = max(max(e) for e in es) + 1
            i = rng.randrange(len(es))
            a, b = es[i]
            es[i] = (a, n); es.append((n, b)); n += 1
            if len(es) > 11:
                continue
            W = [Fraction(rng.randint(1, 20), rng.randint(1, 20)) for _ in es]
            for ie in range(len(es)):
                x = Xval(n, es, W, 0, 1, ie)
                ctot += 1
                if x < 0:
                    cneg += 1
    print("non-SP control: cases=%d, X<0 count=%d" % (ctot, cneg), flush=True)


if __name__ == "__main__":
    main()
