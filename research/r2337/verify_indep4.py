# -*- coding: utf-8 -*-
"""R2341: independent brute-force gate for the |U|=4 symbolic coefficients
(path5, star4) at random integer multiplicities."""
import json
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
import A_sum_general as AG
import pure_star_mtp as PS

tv = sp.symbols('t')


def bf_coeff(pure, nt_edges, alpha):
    n_nt = len(pure)
    ne = len(nt_edges)
    edges = PS.build(pure, nt_edges, n_nt)
    n, a, b, c, e = PS.classes(edges, ne)
    Z = PS.add(n, a, b, c, e)
    ZA = PS.add(n, b, c)
    ZB = PS.add(n, a, c)
    Tc = PS.sub(PS.mul(ZA, ZB), PS.mul(n, Z))
    xm = sum(3 ** i for i, al in enumerate(alpha) if al >= 1)
    poly = sp.Integer(0)
    for (te, xmv), val in Tc.items():
        if xmv == xm:
            poly += int(val) * tv ** te
    return sp.expand(poly)


def check(name, n, U, alpha, rng, trials=2):
    bad = 0
    for tr in range(trials):
        vals = [rng.randint(0, 1) for _ in range(3 * n)]
        pure = [tuple(vals[3 * v:3 * v + 3]) for v in range(n)]
        M = [pure[v] for v in range(n)]
        lhs = AG.coefficient(alpha, U, n, M)
        rhs = bf_coeff(pure, U, alpha)
        if sp.expand(lhs - 2 * rhs) != 0:
            bad += 1
            print('MISMATCH', name, pure, sp.expand(lhs - 2 * rhs),
                  flush=True)
        else:
            print('match', name, 'trial', tr, flush=True)
    print(name, 'trials', trials, 'mismatches', bad, flush=True)
    return {'trials': trials, 'mismatches': bad}


def main():
    rng = random.Random(20261123)
    out = {}
    out['path5'] = check('path5', 5, [(0, 1), (1, 2), (2, 3), (3, 4)],
                         (1, 1, 1, 1), rng)
    out['star4'] = check('star4', 5, [(0, 1), (0, 2), (0, 3), (0, 4)],
                         (1, 1, 1, 1), rng)
    with open(os.path.join(HERE, 'verify_indep4.json'), 'w',
              encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
