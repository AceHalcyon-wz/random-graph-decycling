# -*- coding: utf-8 -*-
"""R2378 probe: absorption criterion for the DC induction.

TE(G) = TE(G-f) + t*(M1+M2) + t^2*TE(G/f).
Induction hypotheses: TE(G-f) >= 0, TE(G/f) >= 0, M2 >= 0 (universal).
Then TE(G) >= 0 follows if  TE(G-f) + t*M1 >= 0.
Test: does every graph admit f != e with (TE(G-f) + t M1) >= 0 (coefficient-wise)?
"""
import itertools
import random

import sympy as sp

import dc_induction as dc

t = sp.Symbol('t')


def fours(n, E):
    return dc.four(n, E, 0, 1, 2, (0, 1))


def TE(n, E):
    ZA, Z1, Ze, AE = fours(n, E)
    return sp.expand(ZA * AE - Z1 * Ze)


def ok(p):
    p = sp.Poly(sp.expand(p), t)
    return all(c >= 0 for c in p.all_coeffs())


def analyse(n, E):
    good = []
    for fidx, (a, b) in enumerate(E):
        if tuple(sorted((a, b))) == (0, 1):
            continue
        n1, E1 = dc.delete_edge(n, E, 0, 1, 2, (0, 1), fidx)
        n2, E2, u2, v2, w2, e2 = dc.contract_edge(n, E, 0, 1, 2, (0, 1), fidx)
        if e2 not in E2 and (e2[1], e2[0]) not in E2:
            continue
        T1 = TE(n1, E1)
        ZA1, Z11, Ze1, AE1 = dc.four(n1, E1, 0, 1, 2, (0, 1))
        ZA2, Z12, Ze2, AE2 = dc.four(n2, E2, u2, v2, w2, e2)
        ZA, Z1, Ze, AE = fours(n, E)
        M1 = sp.expand(ZA1 * AE2 - Z11 * Ze2)
        M2 = sp.expand(ZA2 * AE1 - Z12 * Ze1)
        crit = sp.expand(T1 + t * M1)
        if ok(crit) and ok(M2) and ok(T1):
            good.append((a, b))
    return good


def main():
    fams = []
    allE = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for mm in range(2, 8):
        for comb in itertools.combinations(allE, mm):
            E = list(comb)
            if (0, 1) in E:
                fams.append((5, E))
    random.seed(1313)
    for n in (6, 7):
        allE = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(20):
            mm = random.randint(n, min(len(allE), 9))
            E = random.sample(allE, mm)
            if len({x for e in E for x in e}) == n and (0, 1) in E:
                fams.append((n, E))
    none = 0
    cnts = []
    for (n, E) in fams:
        g = analyse(n, E)
        cnts.append(len(g))
        if not g:
            none += 1
    print('graphs', len(fams), 'no absorbing f', none, 'avg', round(sum(cnts) / len(cnts), 3))


if __name__ == '__main__':
    main()
