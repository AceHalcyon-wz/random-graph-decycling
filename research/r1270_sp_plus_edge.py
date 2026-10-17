"""
R1270. Is "SP + one extra edge" provable for X <= 0 via deletion-contraction?

N = N0 + g with N0 a two-terminal SP network (terminals a,b).  By R1270 (del-contr)
    X(N,e) = X(N0,e) + w_g * C + w_g^2 * X(N/g, e),   e != g.
If (i) N/g is SP (so X(N/g,e) <= 0 by R1265), (ii) X(N0,e) <= 0 (SP, R1265) and
(iii) C <= 0, then X(N,e) <= 0 -> a PROOF for the class "SP + one edge" (which
contains K4 = (K4-e) + e).  This script tests (i)-(iii) plus X(N,e) < 0 exactly.
ASCII only (D-79).
"""
import sys
import random
from fractions import Fraction
sys.path.insert(0, '.')
from research.r1265_one_edge_sp import build, rand_tree, X_of_graph
from research.r1269_equiv import is_sp2
from research.r1267_delcontr import contract
from research.r1254b_series_identity import delta_num


def relabel(n, edges, a, b):
    """canonical-ish relabel keeping order; returns edges, a, b (labels unchanged)."""
    return edges, a, b


def main():
    rng = random.Random(20261029)
    tot = 0
    xpos = 0
    cpos = 0
    ngsp = 0
    ngsp_but_x_ok = 0
    ngsp_but_c_ok = 0
    ex = []

    def wk():
        return Fraction(rng.randint(1, 9), rng.randint(1, 5))

    trials = 0
    while tot < 1500 and trials < 60000:
        trials += 1
        m0 = rng.randint(3, 8)
        tree = rand_tree(rng, m0, wk)
        n, E0, W0, (a, b) = build(tree)
        if m0 < 3:
            continue
        u, v = rng.sample(range(n), 2)
        gilt = (u, v) if u < v else (v, u)
        E = list(E0) + [gilt]
        ig = len(E) - 1
        W = list(W0) + [Fraction(rng.randint(1, 9), rng.randint(1, 5))]
        wg = W[ig]
        # N must be genuinely non-SP for the test to be meaningful
        if is_sp2(E, a, b):
            continue
        # test X(N,e) < 0 for all e != g
        bad_e = None
        for ie in range(len(E)):
            if ie == ig:
                continue
            x = X_of_graph(n, E, W, a, b, ie)
            if x >= 0:
                bad_e = (E[ie], x)
                break
        tot += 1
        if bad_e is not None:
            xpos += 1
            if len(ex) < 8:
                ex.append(("X>=0", n, E, a, b, bad_e))
            continue
        # del-contr at g
        ie = 0
        while ie == ig:
            ie += 1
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
        # is N/g SP?
        ng_sp = is_sp2(E2, a2, b2) if n2 >= 2 else False
        if ng_sp:
            ngsp += 1
        else:
            if Xc <= 0:
                ngsp_but_x_ok += 1
        if C > 0:
            cpos += 1
            if not ng_sp:
                ngsp_but_c_ok += 1
            if len(ex) < 16:
                ex.append(("C>0", n, E, a, b, E[ig], str(C), "N/gSP" if ng_sp else "N/g nonSP"))

    print("SP+one-edge non-SP cases tested: %d" % tot, flush=True)
    print("  X(N,e) >= 0 for some e : %d" % xpos, flush=True)
    print("  N/g is SP              : %d / %d" % (ngsp, tot), flush=True)
    print("  N/g non-SP but X(N/g,e)<=0 : %d" % ngsp_but_x_ok, flush=True)
    print("  cross term C > 0       : %d / %d" % (cpos, tot), flush=True)
    for e in ex:
        print("   ", e, flush=True)


if __name__ == "__main__":
    main()
