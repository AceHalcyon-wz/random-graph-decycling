# -*- coding: utf-8 -*-
"""R2340: explicit coefficients of Bcal(z) = Q(V(z)) for P1..P3 with shared
multiplicities, factored, to expose the combinatorial form."""
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                     # noqa: E402
from A_sum_general import fam_data, is_forest            # noqa: E402

m0, m1, m2 = sp.symbols('m0 m1 m2')
z = sp.symbols('z0 z1 z2 z3')


def all_forests(U, n):
    out = []
    for mask in range(1 << len(U)):
        F = frozenset(i for i in range(len(U)) if (mask >> i) & 1)
        if is_forest(F, U, n):
            out.append(F)
    return out


def build(U, n):
    MULTS = [(m0, m1, m2)]*n
    FS = all_forests(U, n)
    gens = [sp.Integer(0)]*6
    for F in FS:
        w = sp.Integer(1)
        for i in F:
            w *= z[i]
        d = fam_data(F, U, n, MULTS)
        vals = [d[1], d[2], d[3], d[0], d[4], d[5]]
        for j in range(6):
            gens[j] += w*vals[j]
    return [sp.expand(g) for g in gens]


def main():
    rep = {}
    for name, U, n in [('P1', [(0, 1)], 2), ('P2', [(0, 1), (1, 2)], 3)]:
        A, B, G, C, E, Dd = build(U, n)
        Bc = sp.expand(A*B+A*G+B*G+G**2+C*G-C*E-C*Dd)
        py = sp.Poly(Bc, *(z[:len(U)]))
        rep[name] = {}
        print('=====', name, flush=True)
        for mon, coeff in sorted(py.terms()):
            coeff = sp.factor(sp.expand(coeff))
            rep[name][str(mon)] = str(coeff)
            print(mon, '=', coeff, flush=True)
    with open(os.path.join(HERE, 'bcal_terms_P12.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
