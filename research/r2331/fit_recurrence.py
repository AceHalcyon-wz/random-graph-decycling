# -*- coding: utf-8 -*-
"""Does sum A_k on the path family satisfy a coefficientwise-positive linear
recurrence?  If yes, MTP_star on paths is proved for all k by induction.
Fit A_k = P(t) A_{k-1} + Q(t) A_{k-2} with P,Q polynomials of bounded degree,
using k=3,4 to solve and k=5 to validate, for several fixed multiplicities.
"""
import json
import os
import sympy as sp

t = sp.symbols('t')
m0, m1, m2 = sp.symbols('m0 m1 m2')
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               'A_sum_general.json'), encoding='utf-8'))


def Ak(k, mv):
    e = sp.sympify(D['path%d' % k]['poly'])
    return sp.Poly(sp.expand(e.subs({m0: mv[0], m1: mv[1], m2: mv[2]})), t)


def fit(mv, degP=2, degQ=3):
    A = {k: Ak(k, mv) for k in range(1, 6)}
    ps = sp.symbols('p0:%d' % (degP+1))
    qs = sp.symbols('q0:%d' % (degQ+1))
    P = sum(ps[i]*t**i for i in range(degP+1))
    Q = sum(qs[i]*t**i for i in range(degQ+1))
    eqs = []
    for k in (3, 4, 5):
        resid = sp.expand((A[k].as_expr()-P*A[k-1].as_expr()
                           - Q*A[k-2].as_expr()))
        eqs += [sp.Eq(c, 0) for c in sp.Poly(resid, t).all_coeffs()]
    unk = list(ps)+list(qs)
    sol = sp.solve(eqs, unk, dict=True)
    if not sol:
        return {'solvable': False, 'n_eq': len(eqs), 'n_unk': len(unk)}
    s = sol[0]
    Pf = sp.expand(P.subs(s))
    Qf = sp.expand(Q.subs(s))
    def prof(expr):
        v = [sp.simplify(x) for x in sp.Poly(expr, t).all_coeffs()]
        return {'coeffs': [str(x) for x in v],
                'all_rational': all(x.is_Rational is True for x in v),
                'all_nonnegative': all(x.is_Rational and x >= 0 for x in v)}
    return {'solvable': True, 'n_eq': len(eqs), 'n_unk': len(unk),
            'P': str(Pf), 'Q': str(Qf),
            'P_profile': prof(Pf), 'Q_profile': prof(Qf)}


rep = {}
for mv in [(1, 1, 1), (1, 0, 1), (2, 1, 3)]:
    for dp, dq in [(1, 1), (2, 2), (2, 3), (3, 3)]:
        key = 'm%s_d%d_%d' % (str(mv), dp, dq)
        rep[key] = fit(mv, dp, dq)
        print(key, 'solvable', rep[key]['solvable'],
              ('P=' + rep[key]['P'][:60] + ' Q=' + rep[key]['Q'][:60])
              if rep[key]['solvable'] else '', flush=True)
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  'fit_recurrence.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
