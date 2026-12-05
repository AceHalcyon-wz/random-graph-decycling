# -*- coding: utf-8 -*-
"""Constrained-domain test of the alpha_e=1 merge inequality:
    A(merged1,family2) + A(family1,merged2) >= 2 A(family1,family2)
when BOTH families partition the SAME vertex set, i.e.
    a_i + c_i = b_i + d_i = M_i  with all entries nonnegative integers.
MTP_star only needs t-coefficient nonnegativity at nonnegative integer
multiplicities (VALUE level in m), not coefficientwise positivity in m.
"""
import json
import os
import random
import sympy as sp
import polar_general as pg
from base_edge_verify import star as star_poly, t as tv
from A_merge import aggregate, A_of

a = sp.symbols('a0 a1 a2')
c = sp.symbols('c0 c1 c2')
b = sp.symbols('b0 b1 b2')
M = [a[i]+c[i] for i in range(3)]
d = [M[i]-b[i] for i in range(3)]

f1 = [star_poly(tuple(a)), star_poly(tuple(c))]
f2 = [star_poly(tuple(b)), star_poly(tuple(d))]
merged1 = [star_poly(tuple(M))]
merged2 = [star_poly(tuple(M))]
dd1, dd2 = aggregate(f1), aggregate(f2)
m1, m2 = aggregate(merged1), aggregate(merged2)
A00 = A_of(dd1, dd2)
A11 = A_of(m1, dd2)
A12 = A_of(dd1, m2)
EXPR = sp.expand(A11+A12-2*A00)
PY = sp.Poly(EXPR, tv)
COEFFS = [(k, sp.expand(co)) for k, co in
          zip(range(PY.degree(), -1, -1), PY.all_coeffs())]


def main():
    rng = random.Random(20261123)
    syms = list(a)+list(c)+list(b)
    rep = {'checked': 0, 'all_t_coeffs_nonnegative': 0, 'violations': []}
    for it in range(400):
        vals = {}
        for i in range(3):
            ai = rng.randint(0, 3)
            ci = rng.randint(0, 3)
            bi = rng.randint(0, ai+ci)  # ensures d_i >= 0
            vals[a[i]] = ai
            vals[c[i]] = ci
            vals[b[i]] = bi
        row = [int(sp.expand(co.subs(vals))) for k, co in COEFFS]
        rep['checked'] += 1
        if min(row) >= 0:
            rep['all_t_coeffs_nonnegative'] += 1
        else:
            rep['violations'].append({'it': it, 'vals': str(vals),
                                      'min': min(row), 'row': row})
            if len(rep['violations']) >= 5:
                break
        if it % 100 == 0:
            print('it', it, 'ok', rep['all_t_coeffs_nonnegative'], flush=True)
    rep['summary'] = {'checked': rep['checked'],
                      'satisfied': rep['all_t_coeffs_nonnegative'],
                      'violations': len(rep['violations'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'A_merge_numeric.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['violations'][:3]:
        print('VIOLATION', x, flush=True)


if __name__ == '__main__':
    main()
