"""
R1272. Does the DIGON-MERGE identity hold for the ONE-EDGE quantity X?

R1260(a) proved the digon-merge identity for the two-edge invariant Delta:
merging a parallel pair g,g' (neither of e,f) gives
    Delta_G = Delta_{G/h} with w_h := w_g + w_{g'}.
If the SAME identity held for X(N,e) (X(N,e) = X(N/h,e) with w_h = w_g+w_{g'}),
then the del-contr induction over SIMPLE graphs (R1271: always a good g) would
reduce contraction-multigraphs to simple ones and prove Kahn -- impossible.
So we test it.  Exact Fractions.  ASCII only (D-79).
"""
import sys
import random
from fractions import Fraction
sys.path.insert(0, '.')
from research.r1265_one_edge_sp import X_of_graph


def main():
    rng = random.Random(20261105)
    tot = same = 0
    ex = []
    trials = 0
    while tot < 300 and trials < 40000:
        trials += 1
        n = rng.randint(4, 7)
        es = set()
        for u in range(n):
            for v in range(u + 1, n):
                if rng.random() < 0.4:
                    es.add((u, v))
        E0 = sorted(es)
        if len(E0) < 3:
            continue
        # duplicate one edge to make a digon
        i0 = rng.randrange(len(E0))
        g = E0[i0]
        E = list(E0) + [g]            # g is now parallel to itself (indices i0, len-1)
        m = len(E)
        i1, i2 = i0, m - 1
        W = [Fraction(rng.randint(1, 7), rng.randint(1, 4)) for _ in range(m)]
        a, b = rng.sample(range(n), 2)
        cand = [i for i in range(m) if i not in (i1, i2)]
        if not cand:
            continue
        ie = rng.choice(cand)
        X = X_of_graph(n, E, W, a, b, ie)
        # merged graph: drop i2, set weight of i1 to w1 + w2
        Em = [E[i] for i in range(m) if i != i2]
        Wm = [W[i] for i in range(m) if i != i2]
        iem = ie if ie < i2 else ie - 1
        Wm[i1] = W[i1] + W[i2]
        Xm = X_of_graph(n, Em, Wm, a, b, iem)
        tot += 1
        if X == Xm:
            same += 1
        elif len(ex) < 10:
            ex.append((n, E, a, b, E[ie], str(X), str(Xm)))
    print("digon-merge for X: identical %d / %d" % (same, tot), flush=True)
    for e in ex:
        print("   DIFF:", e, flush=True)


if __name__ == "__main__":
    main()
