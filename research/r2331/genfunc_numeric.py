# -*- coding: utf-8 -*-
"""Independent-multiplicity gate for the generating-function inequality:
for random nonnegative INTEGER multiplicities (not shared), check that EVERY
z-coefficient of B_gen(z) is a t-polynomial with nonnegative coefficients.
"""
import json
import os
import random
import sympy as sp
from base_edge_verify import star as star_poly, t as tv
from A_sum_general import fam_data, is_forest

z = sp.symbols('z0 z1 z2 z3 z4')


def zmon(F):
    p = sp.Integer(1)
    for i in F:
        p *= z[i]
    return p


def build(U, n, MULTS):
    FS = [frozenset(i for i in range(len(U)) if (mask >> i) & 1)
          for mask in range(1 << len(U))]
    FS = [F for F in FS if is_forest(F, U, n)]
    gens = [sp.Integer(0)]*6
    for F in FS:
        d = fam_data(F, U, n, MULTS)  # (g,al,be,ga,ep,A,B,C,D) length 9
        vals = [d[1], d[2], d[3], d[0], d[4], d[5]]
        for j in range(6):
            gens[j] += zmon(F)*vals[j]
    return [sp.expand(g) for g in gens]


def main():
    rng = random.Random(20261124)
    rep = {'checked': 0, 'all_nonnegative': 0, 'violations': []}
    cases = [('P3', [(0, 1), (1, 2), (2, 3)], 4),
             ('P4', [(0, 1), (1, 2), (2, 3), (3, 4)], 5)]
    for name, U, n in cases:
        for case in range(60):
            MULTS = [tuple(rng.randint(0, 2) for _ in range(3))
                     for _ in range(n)]
            A, B, G, C, E, Dd = build(U, n, MULTS)
            Bc = sp.expand(A*B+A*G+B*G+G**2+C*G-C*E-C*Dd)
            py = sp.Poly(Bc, *(z[:len(U)]))
            row_min = 0
            worst = None
            for mon, coeff in py.terms():
                coeff = sp.expand(coeff)
                if coeff == 0:
                    continue
                vals = [int(x) for x in sp.Poly(coeff, tv).all_coeffs()]
                if min(vals) < 0:
                    row_min = min(row_min, min(vals))
                    worst = mon
            rep['checked'] += 1
            if row_min >= 0:
                rep['all_nonnegative'] += 1
            else:
                rep['violations'].append({'case': case, 'topology': name,
                                          'MULTS': str(MULTS),
                                          'mon': str(worst), 'min': row_min})
            if case % 20 == 0:
                print(name, case, 'ok', rep['all_nonnegative'], flush=True)
    rep['summary'] = {'checked': rep['checked'],
                      'all_z_coeffs_nonnegative': rep['all_nonnegative'],
                      'violations': len(rep['violations'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'genfunc_numeric.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['violations'][:3]:
        print('VIOLATION', x, flush=True)


if __name__ == '__main__':
    main()
