"""
R1270b. Does the deletion-contraction route survive past "SP + one edge"?

General recipe for proving X <= 0 over ALL graphs: write G = T + (added edges)
(T a spanning tree), add the edges one at a time; at each step del-contr at the
last added edge g needs the cross term C <= 0.  r1270 showed C <= 0 for g with
N - g in SP (0/1500).  If C <= 0 also held when N - g is only "SP + one edge",
the induction would reach every graph, i.e. prove Kahn -- impossible (Kahn is
open).  So a C > 0 must appear here; we look for it.  ASCII only (D-79).
"""
import sys
import random
from fractions import Fraction
sys.path.insert(0, '.')
from research.r1265_one_edge_sp import build, rand_tree, X_of_graph
from research.r1269_equiv import is_sp2
from research.r1267_delcontr import contract


def main():
    rng = random.Random(20261030)
    tot = 0
    cpos = 0
    xpos = 0
    ex = []

    def wk():
        return Fraction(rng.randint(1, 9), rng.randint(1, 5))

    trials = 0
    while tot < 1200 and trials < 80000:
        trials += 1
        m0 = rng.randint(3, 6)
        tree = rand_tree(rng, m0, wk)
        n, E0, W0, (a, b) = build(tree)
        have = set(tuple(sorted(e)) for e in E0)
        added = []
        for _ in range(2):
            for _try in range(30):
                u, v = rng.sample(range(n), 2)
                g = (u, v) if u < v else (v, u)
                if g not in have and g not in added:
                    added.append(g)
                    break
        if len(added) < 2:
            continue
        E = list(E0) + added
        W = list(W0) + [Fraction(rng.randint(1, 9), rng.randint(1, 5)) for _ in added]
        g1 = len(E0)
        g2 = len(E0) + 1
        if is_sp2(E, a, b):
            continue
        for ig in (g1, g2):
            # require M = N - g to be genuinely non-SP (else it is the k=0 case)
            M = [E[i] for i in range(len(E)) if i != ig]
            if is_sp2(M, a, b):
                continue
            wg = W[ig]
            ie = 0 if ig != 0 else 1
            # X(N,e) < 0 for all e != g
            badx = None
            for e_ in range(len(E)):
                if e_ == ig:
                    continue
                if X_of_graph(n, E, W, a, b, e_) >= 0:
                    badx = e_
                    break
            tot += 1
            if badx is not None:
                xpos += 1
            XN = X_of_graph(n, E, W, a, b, ie)
            keep = [i for i in range(len(E)) if i != ig]
            E1 = [E[i] for i in keep]
            W1 = [W[i] for i in keep]
            ie1 = keep.index(ie)
            Xd = X_of_graph(n, E1, W1, a, b, ie1)
            n2, E2, W2, a2, b2, ie2 = contract(n, E, W, a, b, ie, ig)
            if ie2 is None:
                continue
            Xc = X_of_graph(n2, E2, W2, a2, b2, ie2)
            C = (XN - Xd - wg * wg * Xc) / wg
            if C > 0:
                cpos += 1
                if len(ex) < 10:
                    ex.append((n, E, a, b, E[ig], str(C), "N/gSP" if is_sp2(E2, a2, b2) else "N/g nonSP"))
            break  # one g per instance is enough
    print("SP+two-edge cases (g with N-g non-SP): %d" % tot, flush=True)
    print("  X(N,e) >= 0 for some e : %d" % xpos, flush=True)
    print("  cross term C > 0       : %d" % cpos, flush=True)
    for e in ex:
        print("   ", e, flush=True)


if __name__ == "__main__":
    main()
