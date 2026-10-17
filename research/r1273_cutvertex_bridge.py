"""
R1272. Two structural lemmas extending X <= 0 beyond SP.

(BRIDGE) If e is a bridge of N then X(N,e) = 0 if a,b lie on the same side of e,
and X(N,e) = -Z^0 B^1 < 0 if a,b are separated by e.  (Proof: forests either
contain e or not; on the same side a~b is independent of e so Z^0=Z^1, B^0=B^1;
when a,b are separated B^0=0.)

(CUT VERTEX) If v is a cut vertex of N and e lies in a block/branch B attached to
the rest only at v with {a,b} NOT in B (except possibly v), then every a-b path
avoids B\\{v}, so a~b is independent of F cap B; hence Z^s = Z^s(B) Z(N-B),
B^s = Z^s(B) B(N-B) and X(N,e) = 0.  NOTE: B may be NON-SP (e.g. K4), so this
strictly extends R1265.

Exact Fractions.  ASCII only (D-79).
"""
import sys
import random
from fractions import Fraction
sys.path.insert(0, '.')
from research.r1265_one_edge_sp import X_of_graph, zb
from research.r1269_equiv import is_sp2


def X(n, E, W, a, b, ie):
    return X_of_graph(n, E, W, a, b, ie)


def case_bridge_same(rng):
    # C_a containing a,b plus a separate part joined by the bridge e
    E = [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (4, 5)]   # e=(2,3) is a bridge
    n = 6
    return n, E, 0, 1, E.index((2, 3))


def case_bridge_sep(rng):
    E = [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (4, 5)]
    n = 6
    return n, E, 0, 5, E.index((2, 3))   # a in {0,1,2}, b in {3,4,5}


def case_cutvertex_K4(rng):
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    E = K4 + [(3, 4), (4, 5)]              # v=3, outside path 3-4-5
    n = 6
    return n, E, 4, 5, E.index((0, 1))     # e inside K4 block


def case_cutvertex_K33(rng):
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    E = K33 + [(0, 6), (6, 7)]             # cut vertex 0, outside path 0-6-7
    n = 8
    return n, E, 6, 7, E.index((1, 3))     # e inside K33 block


def main():
    rng = random.Random(20261107)
    tests = [
        ("bridge_same", case_bridge_same, "zero"),
        ("bridge_sep", case_bridge_sep, "neg"),
        ("cutvertex_K4", case_cutvertex_K4, "zero"),
        ("cutvertex_K33", case_cutvertex_K33, "zero"),
    ]
    for (name, fn, kind) in tests:
        ok = 0
        tot = 0
        for _ in range(40):
            n, E, a, b, ie = fn(rng)
            W = [Fraction(rng.randint(1, 9), rng.randint(1, 5)) for _ in E]
            Xv = X(n, E, W, a, b, ie)
            tot += 1
            if kind == "zero":
                ok += 1 if Xv == 0 else 0
            else:
                ok += 1 if Xv < 0 else 0
        print("  %-14s %s : %d / %d" % (name, kind, ok, tot), flush=True)


if __name__ == "__main__":
    main()
