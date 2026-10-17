# -*- coding: utf-8 -*-
"""
R1352-A -- 2-cut multiplicativity of C11 (consequence of R1338's class-wise
substitution, if the latter applies to the full graph incl. star edges).

Claim to test:
  N = N1 ∪ N2 sharing exactly {s,t}, markers a,b,y1,y2 ∈ N1, g outside.
  M = N2 (two-terminal network); c_M = Z_M^c / Z_M^d  (s~t / s!~t sums).
  N' = N1 + edge {s,t} (plain edge, no weight attached in coeff basis)...
  Then   C11(N)  =  (Z_M^d)^2 * C11(N' with st-edge weight c_M)
in the COEFFICIENT basis w.r.t. N1-edges (the st-edge weight replaced by
c_M; N2 edges integrated out).

We verify numerically at random rational weights: compute C11 of N by the
engine (Dg_poly, coefficient basis in all edges), evaluate at N1-weights
and N2 = two-path weights, compare with (Z_M^d)^2 * C11(N1+st) evaluated
with st-weight = c_M.

Usage: python research/r1352a_2cut_multiplicative.py
"""
import sys
import itertools
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps
from r1341l_second_coeff import Dg_poly


def c11_eval(n, H, g, a, b, y1, y2, ws):
    """exact C11 value at edge weights ws (list over H)."""
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    val = Fraction(0)
    for e, c in Dg.items():
        if e[mH] == 1 and e[mH + 1] == 1:
            t = Fraction(c)
            for i, ex in enumerate(e[:mH]):
                if ex:
                    t *= ws[i] ** ex
            val += t
    return val


def zc_zd(n, E, s, t, ws):
    """Z^c (s~t) and Z^d (s!~t) of a graph at weights ws."""
    zc = zd = Fraction(0)
    for mask in forests(n, E):
        find = comps(n, E, mask)
        w = Fraction(1)
        for i, ex in enumerate(range(len(E))):
            if mask >> i & 1:
                w *= ws[i]
        if find(s) == find(t):
            zc += w
        else:
            zd += w
    return zc, zd


def main():
    rnd = random.Random(1352)
    # N1: paw 0-1,1-2,2-0,2-3 with markers a=0,b=1,y1=2,y2=3; g=4
    # choose the 2-cut {s,t} = {2,3} (the pendant edge side? make N2 attach
    # at s=2,t=3? that would parallel the edge (2,3). Use s=0,t=2.)
    N1E = [(0, 1), (1, 2), (2, 0), (2, 3)]
    n1 = 4
    s, t = 0, 2
    # N2: two-path s(0) - x(4) - t(2) with NEW vertex x=4
    n = 5
    N2E = [(0, 4), (4, 2)]
    # full graph edge list in a fixed vertex labelling (keep N1 first)
    Efull = N1E + N2E
    g, a, b, y1, y2 = 5, 0, 1, 2, 3  # g = new vertex 5
    N = 6
    ok = True
    for trial in range(30):
        w1 = [Fraction(rnd.randint(1, 9)) for _ in N1E]
        w2 = [Fraction(rnd.randint(1, 9)) for _ in N2E]
        # engine: n=6 vertices {0..5}; note N2 vertex x=4 and g=5
        val_full = c11_eval(N, Efull, g, a, b, y1, y2, w1 + w2)
        # M = N2 on vertices {0,2,4}
        c, d = zc_zd(5, N2E, s, t, w2)   # careful: labels 0,4,2 in n=5
        cM = c / d
        # N' = N1 + st edge; compute C11 with st-weight cM:
        # engine on H' = N1E + [(s,t)] (weight cM for the st edge)
        Hp = N1E + [(s, t)]
        wp = w1 + [cM]
        val_p = c11_eval(N, Hp, g, a, b, y1, y2, wp)
        lhs = val_full
        rhs = d * d * val_p
        if lhs != rhs:
            ok = False
            print("MISMATCH:", trial, lhs, rhs, "cM=", cM)
    print("2-cut multiplicativity C11(N) = (Z^d)^2 * C11(N') holds:",
          ok)


if __name__ == "__main__":
    main()
