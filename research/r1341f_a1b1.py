# -*- coding: utf-8 -*-
"""
R1341-F -- sharper sufficient form of R1341-E.

With I,II,III,IV,V the connectivity-pattern forest sums of H on {a,b,x}:
    R1341-E asks   II*(I+II+III+IV) + III*IV - I*V >= 0
and since  II*(I+II+III+IV) + III*IV = I*II + (II+III)*(II+IV),  a SUFFICIENT
(stronger-looking) form is
    (II+III)*(II+IV) >= I*V        i.e.   A1*B1 >= I*V
where
    A1 = #{F : |comp(a) cap {b,x}| = 1},  B1 = #{F : |comp(b) cap {a,x}| = 1},
    I  = #{F : comp(a) cap {b,x} = empty}, V = #{F : {a,b,x} all connected}.

Both tested coefficientwise.
Usage: python research/r1341f_a1b1.py exh 5 6
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom, padd, psub, pmulpoly
from r1341e_zeta_ineq import zeta, paddpoly


def mode_exh(nmax=5, mmax=6, seed=7):
    rnd = random.Random(seed)
    tot = neg = 0
    worst = None
    for n in range(3, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for m in range(1, min(mmax, len(allp)) + 1):
            for eset in itertools.combinations(allp, m):
                if m >= 6 and rnd.random() > 0.35:
                    continue
                for a, b, y in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    tot += 1
                    I, II, III, IV, V = zeta(n, list(eset), a, b, y)
                    A1 = paddpoly(II, III)
                    B1 = paddpoly(II, IV)
                    R = psub(pmulpoly(A1, B1), pmulpoly(I, V))
                    if R:
                        mn = min(R.values())
                        if mn < 0:
                            neg += 1
                            if worst is None or mn < worst[0]:
                                worst = (mn, n, list(eset), (a, b, y))
    print(f"A1*B1 >= I*V : {tot} configs (n<= {nmax}, m<= {mmax}), {neg} negative coefficients")
    if worst:
        print("   worst:", worst)
    return tot, neg


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5,
             int(sys.argv[3]) if len(sys.argv) > 3 else 6)
