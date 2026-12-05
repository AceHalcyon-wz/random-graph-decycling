# -*- coding: utf-8 -*-
"""R2157: audit of the q-random-cluster proof chain quoted for R1725-D.

Chain as written: set p_e = q t_e/(1+q t_e); as q->0 the RC measure tends to the
arboreal gas; "for every q>0 use FKG and Holley" to get monotonicity in each edge
weight; then take q->0.

Fact checked here (exact rationals): for q<1 the random-cluster measure is NOT
positively associated (FKG fails).  Witness: triangle, q=1/2, equal edge weights.
Also checks the q-family limit weights and the *specific* monotonicity
d p(s~t)/d r_e >= 0 on the triangle (which does hold, so the target survives).
"""
from fractions import Fraction

TRI = [(0, 1), (1, 2), (2, 0)]


def _comps_and_conn(msk):
    par = [0, 1, 2]

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in range(3):
        if msk >> i & 1:
            a, b = TRI[i]
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
    return len({f(x) for x in range(3)}), f(0) == f(1)


def rc_triangle(q, r):
    w = {}
    Z = Fraction(0)
    for msk in range(8):
        k, _ = _comps_and_conn(msk)
        wt = q ** k
        for i in range(3):
            if msk >> i & 1:
                wt *= r[i]
        w[msk] = wt
        Z += wt

    def event(pred):
        return sum(wt for m, wt in w.items() if pred(m)) / Z

    return (Z, event(lambda m: m >> 0 & 1), event(lambda m: m >> 1 & 1),
            event(lambda m: (m >> 0 & 1) and (m >> 1 & 1)),
            event(lambda m: _comps_and_conn(m)[1]))


if __name__ == '__main__':
    print('FKG test for increasing events {e1 in F}, {e2 in F}:')
    for q in (Fraction(1, 2), Fraction(9, 10), Fraction(1), Fraction(2)):
        for r in ([Fraction(1), Fraction(1), Fraction(1)],
                  [Fraction(1, 2), Fraction(1, 3), Fraction(1)]):
            Z, p1, p2, p12, pst = rc_triangle(q, r)
            print(f'  q={q} r={[str(x) for x in r]}: P(e1)={p1} P(e2)={p2} '
                  f'P(e1e2)={p12} margin={float(p12 - p1 * p2):+.6f}')

    print('\nMonotonicity of p(s~t) in r_1 (triangle, exact values):')
    for q in (Fraction(1, 2), Fraction(1), Fraction(2)):
        vals = []
        for r1 in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
            vals.append(rc_triangle(q, [r1, Fraction(1), Fraction(1)])[4])
        diffs = [float(vals[i + 1] - vals[i]) for i in range(len(vals) - 1)]
        print(f'  q={q}: p_st={[str(v) for v in vals]} diffs={diffs}')
