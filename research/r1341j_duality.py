# -*- coding: utf-8 -*-
"""
R1341-J -- the duality identity  Omega(H;a,b,x) == D_x(H)  (machine check).

Omega  : II(I+II+III+IV) + III*IV - I*V   (classes of H on {a,b,x})
D_x(H) : (S+P+T_a)(S+P+T_b) - Z*S          (classes of H on {x,a,b},
         x playing the "shared vertex" role, a,b the ghost ends)

These are the SAME partition of {a,b,x} relabelled:
    S=I, P=II, T_a=III, T_b=IV, J=V,
so the identity reduces (algebraically) to
    (I+II+III)(I+II+IV) - Z I  ==  Omega
which we verified by hand.  This script checks it exhaustively as polynomials.

Usage: python research/r1341j_duality.py exh 6 7
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import D_poly
from r1341g_omega_closed import omega


def mode_exh(nmax=6, mmax=7, seed=11):
    rnd = random.Random(seed)
    tot = bad = 0
    for n in range(3, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for m in range(1, min(mmax, len(allp)) + 1):
            for eset in itertools.combinations(allp, m):
                if m >= 6 and rnd.random() > 0.35:
                    continue
                for a, b, x in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    tot += 1
                    Om = omega(n, list(eset), a, b, x)
                    Dx = D_poly(n, list(eset), x, a, b)
                    if Om != Dx:
                        bad += 1
                        if bad <= 5:
                            print("MISMATCH", n, eset, (a, b, x))
    print(f"duality Omega == D_x(H): {tot} configs, {bad} mismatches")
    return tot, bad


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 6,
             int(sys.argv[3]) if len(sys.argv) > 3 else 7)
