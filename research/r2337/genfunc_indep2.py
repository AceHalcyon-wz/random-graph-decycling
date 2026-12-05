# -*- coding: utf-8 -*-
"""R2340: generating-function certificate Bcal(z) with independent star
multiplicities for a chosen U (P3, star3, P4)."""
import json
import os
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                     # noqa: E402
from A_sum_general import fam_data, is_forest            # noqa: E402

z = sp.symbols('z0 z1 z2 z3 z4')

CASES = {
    'P3': ([(0, 1), (1, 2), (2, 3)], 4),
    'star3': ([(0, 1), (0, 2), (0, 3)], 4),
    'P4': ([(0, 1), (1, 2), (2, 3), (3, 4)], 5),
}


def all_forests(U, n):
    out = []
    for mask in range(1 << len(U)):
        F = frozenset(i for i in range(len(U)) if (mask >> i) & 1)
        if is_forest(F, U, n):
            out.append(F)
    return out


def build(U, n, MULTS):
    FS = all_forests(U, n)
    gens = [sp.Integer(0)] * 6
    for F in FS:
        w = sp.Integer(1)
        for i in F:
            w *= z[i]
        d = fam_data(F, U, n, MULTS)
        vals = [d[1], d[2], d[3], d[0], d[4], d[5]]
        for j in range(6):
            gens[j] += w * vals[j]
    return [sp.expand(g) for g in gens]


def main():
    name = sys.argv[1]
    U, n = CASES[name]
    MULTS = [sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)) for v in range(n)]
    syms = [s for tup in MULTS for s in tup] + [tv]
    t0 = time.time()
    A, B, G, C, E, D = build(U, n, MULTS)
    print('built aggregates', time.time() - t0, flush=True)
    Bc = sp.expand(A*B + A*G + B*G + G**2 + C*G - C*E - C*D)
    print('built Bcal', time.time() - t0, flush=True)
    py = sp.Poly(Bc, *(z[:len(U)]))
    bad = 0
    total = 0
    worst = None
    for mon, coeff in py.terms():
        coeff = sp.expand(coeff)
        if coeff == 0:
            continue
        total += 1
        vals = [int(x) for x in sp.Poly(coeff, *syms).coeffs()]
        mn = min(vals)
        if mn < 0:
            bad += 1
            if worst is None or mn < worst[1]:
                worst = (mon, mn)
        print('mon', mon, 'min', mn, 'neg', sum(1 for x in vals if x < 0),
              flush=True)
    rep = {'n_terms': total, 'negative': bad, 'worst': str(worst),
           'seconds': time.time() - t0}
    out = os.path.join(HERE, 'genfunc_indep_%s.json' % name)
    with open(out, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(name, rep, flush=True)


if __name__ == '__main__':
    main()
