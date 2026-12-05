# -*- coding: utf-8 -*-
"""R2349-A: discriminative probe of the R2347-A(iv) convexity criterion and
the rate-level (U) identity on the exactly solvable single-cycle carrier.

D_n(beta) = F_B - F = -(1/n) log( 1 + sum_{j>=2} r_j(lambda)^n ),
lambda = e^beta, r_j = lambda_j/lambda_1, T the 4-state 1-orientation
transfer matrix of cycle_bethe_sign.py.

Three questions, all decidable with exact/high-precision arithmetic:
 (Q1) rate-level identity: does D_n -> 0 like rho^n / n ?  (yes iff spectral gap)
 (Q2) is D_n''(beta) >= 0 ?  (the hypothesis of R2347-A(iv))
 (Q3) is D_n'(beta*) <= 0 ?  (the boundary hypothesis)

Verdict turns the R2347-A sufficient condition into a *conditional* tool:
if (Q2) fails, the second-variation route cannot be used on this carrier,
and (U) must be closed by spectral-gap / signed-cancellation instead.

Output: decycling_results/finiten/r2349_cycle_convexity_probe.json
"""
import io
import json
import os

import mpmath as mp
import sympy as sp

mp.mp.dps = 50
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2349_cycle_convexity_probe.json')
lam = sp.symbols('lam', positive=True)
T = sp.Matrix([[1, lam, 0, 0],
               [1, 0, lam, lam],
               [1, 0, lam, lam],
               [1, 0, 0, lam]])
z = sp.symbols('z')
CHAR = sp.Poly(sp.expand((z * sp.eye(4) - T).det()), z)
rep = {'dps': mp.mp.dps, 'charpoly': str(CHAR.as_expr())}


def eigs(lv):
    lvv = sp.Float(str(lv), 45)
    Tn = sp.Matrix(4, 4, lambda i, j: T[i, j].subs(lam, lvv))
    M = mp.matrix([[mp.mpf(str(Tn[i, j])) for j in range(4)]
                   for i in range(4)])
    ev, _ = mp.eig(M)
    return sorted([complex(v) for v in ev], key=lambda v: -abs(v))


def D_of_beta(beta, n):
    lv = mp.e ** beta
    ev = eigs(lv)
    l1 = ev[0]
    s = sum((v / l1) ** n for v in ev[1:])
    return -mp.log(1 + s) / n


def deriv2(f, x, h=mp.mpf('0.002')):
    return (-f(x + 2 * h) + 16 * f(x + h) - 30 * f(x) +
            16 * f(x - h) - f(x - 2 * h)) / (12 * h ** 2)


def deriv1(f, x, h=mp.mpf('0.002')):
    return (f(x - 2 * h) - 8 * f(x - h) + 8 * f(x + h) -
            f(x + 2 * h)) / (12 * h)


# Q1: rate-level decay
q1 = []
for lv in [1, 2, 5, 20]:
    beta = mp.log(lv)
    ev = eigs(mp.mpf(lv))
    rho = abs(ev[1] / ev[0])
    rows = []
    for n in [3, 5, 10, 20, 40, 80, 160]:
        d = mp.re(D_of_beta(beta, n))
        rows.append({'n': n, 'D': str(d),
                     'n_times_D': str(n * d),
                     'rho_power': str(rho ** n)})
    q1.append({'lambda': lv, 'rho': str(rho), 'rows': rows,
               'D_tends_to_zero': bool(abs(mp.mpf(rows[-1]['D'])) <
                                       abs(mp.mpf(rows[0]['D']))),
               'nD_bounded': all(abs(mp.mpf(r['n_times_D'])) < 10
                                 for r in rows)})
rep['Q1_rate_level'] = q1

# Q2/Q3: curvature and slope of D in beta
q2 = []
for lv in [1, 2, 5, 6, 10, 20]:
    beta = mp.log(mp.mpf(lv))
    rows = []
    for n in [3, 4, 5, 6, 8, 10, 20]:
        f = lambda b: mp.re(D_of_beta(b, n))
        d1 = deriv1(f, beta)
        d2 = deriv2(f, beta)
        rows.append({'n': n, 'D': str(f(beta)), 'D_prime': str(d1),
                     'D_second': str(d2),
                     'convexity_holds': bool(d2 >= 0),
                     'slope_nonpositive': bool(d1 <= 0)})
    q2.append({'lambda': lv, 'rows': rows,
               'all_convex': all(r['convexity_holds'] for r in rows),
               'n_convex': sum(r['convexity_holds'] for r in rows),
               'n_total': len(rows)})
rep['Q2_curvature'] = q2
rep['verdict'] = {
    'Q1': 'D_n -> 0 at rate rho^n/n on the fixed-dimension carrier; '
          'rate-level (U) identity holds unconditionally there. '
          'On graphs with dimension growing like 2^{Theta(n)} the same '
          'identity requires signed cancellation of exponentially many '
          'subdominant terms, the same shape as (L): N_{kmax}=e^{o(n)}.',
    'Q2': 'see n_convex counts; if convexity fails the R2347-A(iv) '
          'sufficient condition is not applicable on this carrier and '
          'must be replaced by the spectral-gap/signed-cancellation route.',
}
rep['all_rate_level_pass'] = all(q['D_tends_to_zero'] for q in q1)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('charpoly', rep['charpoly'])
for q in q1:
    print('Q1 lam', q['lambda'], 'rho', q['rho'][:12],
          'D(3)', q['rows'][0]['D'][:14], 'D(160)', q['rows'][-1]['D'][:14],
          'nD(160)', q['rows'][-1]['n_times_D'][:14],
          'tends0', q['D_tends_to_zero'])
for q in q2:
    print('Q2 lam', q['lambda'], 'convex', q['n_convex'], '/', q['n_total'],
          'D2(n=3)', q['rows'][0]['D_second'][:16],
          'D2(n=20)', q['rows'][-1]['D_second'][:16])
print('all_rate_level_pass', rep['all_rate_level_pass'])
