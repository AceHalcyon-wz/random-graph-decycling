"""
R1270c. Locate the first C > 0 (the obstruction to the del-contr induction),
scanning over ALL distinguished edges e (C depends on e).

Part A: N = SP + 1 edge, g = the extra edge, all e != g.
Part B: random general graphs, random g, all e != g; record whether N-g is
        two-terminal SP and whether N/g is SP.
ASCII only (D-79).
"""
import sys
import random
from fractions import Fraction
sys.path.insert(0, '.')
from research.r1265_one_edge_sp import build, rand_tree, X_of_graph
from research.r1269_equiv import is_sp2
from research.r1267_delcontr import contract


def Cval(n, E, W, a, b, ie, ig):
    wg = W[ig]
    XN = X_of_graph(n, E, W, a, b, ie)
    keep = [i for i in range(len(E)) if i != ig]
    E1 = [E[i] for i in keep]
    W1 = [W[i] for i in keep]
    ie1 = keep.index(ie)
    Xd = X_of_graph(n, E1, W1, a, b, ie1)
    n2, E2, W2, a2, b2, ie2 = contract(n, E, W, a, b, ie, ig)
    if ie2 is None:
        return None
    Xc = X_of_graph(n2, E2, W2, a2, b2, ie2)
    return (XN - Xd - wg * wg * Xc) / wg


def main():
    rng = random.Random(20261031)

    def wk():
        return Fraction(rng.randint(1, 9), rng.randint(1, 5))

    # ---- Part A: SP + 1 edge, all e ----
    print("== Part A: SP + 1 edge, g = extra edge, ALL e ==", flush=True)
    tot = cpos = 0
    maxC = None
    trials = 0
    while tot < 200 and trials < 20000:
        trials += 1
        m0 = rng.randint(3, 7)
        n, E0, W0, (a, b) = build(rand_tree(rng, m0, wk))
        u, v = rng.sample(range(n), 2)
        g = (u, v) if u < v else (v, u)
        E = list(E0) + [g]
        ig = len(E) - 1
        W = list(W0) + [Fraction(rng.randint(1, 9), rng.randint(1, 5))]
        if is_sp2(E, a, b):
            continue
        tot += 1
        for ie in range(len(E)):
            if ie == ig:
                continue
            C = Cval(n, E, W, a, b, ie, ig)
            if C is None:
                continue
            if maxC is None or C > maxC:
                maxC = C
            if C > 0:
                cpos += 1
                print("   A C>0: e=%s C=%s n=%d m=%d" % (E[ie], C, n, len(E)),
                      flush=True)
    print("  Part A: instances=%d  (e,C) pairs with C>0 = %d  maxC=%s"
          % (tot, cpos, maxC), flush=True)

    # ---- Part B: general random graphs, all e ----
    print("== Part B: random general graphs, random g, ALL e ==", flush=True)
    totB = cposB = 0
    spn = 0
    ngsp = 0
    ex = []
    trials = 0
    while totB < 800 and trials < 40000:
        trials += 1
        n = rng.randint(5, 9)
        es = set()
        for u in range(n):
            for v in range(u + 1, n):
                if rng.random() < 0.4:
                    es.add((u, v))
        E = sorted(es)
        m = len(E)
        if m < 4 or m > 10:
            continue
        a, b = rng.sample(range(n), 2)
        ig = rng.randrange(m)
        W = [Fraction(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(m)]
        totB += 1
        E1 = [E[i] for i in range(m) if i != ig]
        is_sp_minus = is_sp2(E1, a, b)
        if is_sp_minus:
            spn += 1
        for ie in range(m):
            if ie == ig:
                continue
            C = Cval(n, E, W, a, b, ie, ig)
            if C is None:
                continue
            if C > 0:
                cposB += 1
                if len(ex) < 12:
                    ex.append((n, E, a, b, E[ie], E[ig], str(C),
                               "N-g SP" if is_sp_minus else "N-g nonSP"))
                break
    print("  Part B: instances=%d  with some C>0 = %d  (N-g 2term-SP=%d)"
          % (totB, cposB, spn), flush=True)
    for e in ex:
        print("   B:", e, flush=True)


if __name__ == "__main__":
    main()
