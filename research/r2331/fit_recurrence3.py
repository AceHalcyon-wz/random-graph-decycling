# -*- coding: utf-8 -*-
"""Fit a THIRD-order recurrence A_k = P A_{k-1} + Q A_{k-2} + R A_{k-3}
on the path family (k=4,5,6), with P,Q,R polynomials in t (fixed m).
If P,Q,R have nonnegative coefficients, MTP_star on paths follows for all k.
"""
import json
import os
import sympy as sp

t = sp.symbols('t')
m0, m1, m2 = sp.symbols('m0 m1 m2')
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, 'A_sum_general.json'), encoding='utf-8'))


def Ak(k, mv):
    e = sp.sympify(D['path%d' % k]['poly'])
    return sp.expand(e.subs({m0: mv[0], m1: mv[1], m2: mv[2]}))


def fit(mv, deg=2):
    A = {k: Ak(k, mv) for k in range(1, 7)}
    P = sp.symbols('p0:%d' % (deg+1))
    Q = sp.symbols('q0:%d' % (deg+1))
    R = sp.symbols('r0:%d' % (deg+1))
    Pp = sum(P[i]*t**i for i in range(deg+1))
    Qp = sum(Q[i]*t**i for i in range(deg+1))
    Rp = sum(R[i]*t**i for i in range(deg+1))
    eqs = []
    for k in (4, 5, 6):
        resid = sp.expand(A[k]-Pp*A[k-1]-Qp*A[k-2]-Rp*A[k-3])
        eqs += list(sp.Poly(resid, t).all_coeffs())
    unk = list(P)+list(Q)+list(R)
    eqs = [sp.expand(e) for e in eqs if e != 0]
    sol = sp.linsolve(eqs, unk)
    sols = list(sol)
    if not sols:
        return {'solvable': False, 'n_eq': len(eqs), 'n_unk': len(unk)}
    s = sols[0]
    if any(x.free_symbols - set() for x in s):
        return {'solvable': 'parametric', 'sol': str(s)[:200]}
    sub = dict(zip(unk, s))
    Pf, Qf, Rf = (sp.expand(x.subs(sub)) for x in (Pp, Qp, Rp))
    cs = []
    for name, expr in [('P', Pf), ('Q', Qf), ('R', Rf)]:
        v = [sp.Rational(x) for x in sp.Poly(expr, t).all_coeffs()]
        cs.append((name, [str(x) for x in v],
                   all(x >= 0 for x in v)))
    return {'solvable': True, 'n_eq': len(eqs), 'n_unk': len(unk),
            'coeffs': cs,
            'all_nonnegative': all(x[2] for x in cs)}


rep = {}
for mv in [(1, 1, 1), (1, 0, 1), (2, 1, 3)]:
    for deg in [1, 2, 3]:
        key = 'm%s_d%d' % (str(mv), deg)
        rep[key] = fit(mv, deg)
        print(key, rep[key].get('solvable'),
              rep[key].get('all_nonnegative'), flush=True)
        if rep[key].get('solvable') is True:
            for c in rep[key]['coeffs']:
                print('   ', c[0], c[1], 'pos', c[2], flush=True)
fn = os.path.join(HERE, 'fit_recurrence3.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
