# -*- coding: utf-8 -*-
"""R2360-A(ii): exact no-go for a DIAGONAL 2-jet lift of the five-count
generating functions on the single-edge master matrix.

If the four generating functions (G,U,V,W) were the coefficients of
  det(A + eps diag(beta) + delta diag(gamma) - eps*delta diag(d))
in the 2-jet ring eps^2=delta^2=0, with A the R2359-A master matrix, then
  U = tr(adjA diag(beta)) = sum_i (adjA)_{ii} beta_i .
For U = single edge with vertex data (a_v,b_v,c_v) this gives the linear
system
  (1+t w_1) beta_0 + (1+t w_0) beta_1 = u_0(1+t w_1) + u_1(1+t w_0)
  beta_0 + beta_1 = u_01 .
Eliminating beta_1 yields beta_0 = RHS / (t (w_1-w_0)). This script checks
exactly whether t(w_1-w_0) divides RHS in the polynomial ring; if not, no
polynomial diagonal 2-jet lift exists (the lift must be rank-one or higher).
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2360_diagonal_twojet_nogo.json')
t = sp.symbols('t')
a0, b0, c0, a1, b1, c1 = sp.symbols('a0 b0 c0 a1 b1 c1')
rep = {'sympy': sp.__version__}

w0 = a0 + b0 + c0
w1 = a1 + b1 + c1
g0, g1 = 1 + t * w0, 1 + t * w1
u0 = a0 * (b0 + c0) * t**2
u1 = a1 * (b1 + c1) * t**2
u01 = (a0 + a1) * (b0 + b1 + c0 + c1) * t**2

# master matrix A and adjugate, exact
z = sp.symbols('z')
A = sp.Matrix([[g0 + z, 1 + z], [z, g1 + z]])
adj = A.adjugate()
rep['A'] = str(A.tolist())
rep['adjA'] = str(adj.tolist())
rep['detA_minus_G'] = str(sp.expand(A.det() - (g0 * g1 + z * (1 + t * (w0 + w1)))))

rhs = sp.expand(u0 * g1 + u1 * g0 - g0 * u01)
den = sp.expand(t * (w1 - w0))
q, r = sp.div(sp.Poly(rhs, t, a0, b0, c0, a1, b1, c1),
              sp.Poly(den, t, a0, b0, c0, a1, b1, c1))
beta0 = sp.cancel(rhs / den)
rep['rhs'] = str(sp.factor(rhs))
rep['denominator'] = str(sp.factor(den))
rep['polynomial_division_remainder'] = str(r.as_expr())
rep['remainder_is_zero'] = bool(r.as_expr() == 0)
rep['beta0_denominator'] = str(sp.factor(sp.together(beta0).as_numer_denom()[1]))
rep['beta0_has_denominator'] = bool(sp.together(beta0).as_numer_denom()[1] != 1)
rep['beta0'] = str(sp.factor(beta0))[:600]

# independent numeric spot check: pick random integer data, solve linear system
import random
random.seed(20261107)
spot = []
for _ in range(6):
    vals = {a0: random.randint(0, 3), b0: random.randint(0, 3),
            c0: random.randint(0, 3), a1: random.randint(0, 3),
            b1: random.randint(0, 3), c1: random.randint(0, 3)}
    den_v = den.subs(vals)
    rhs_v = rhs.subs(vals)
    spot.append({'data': [vals[x] for x in (a0, b0, c0, a1, b1, c1)],
                 'den': sp.nsimplify(den_v), 'rhs': sp.nsimplify(rhs_v),
                 'ratio_is_polynomial_in_t': bool(den_v != 0 and
                     sp.simplify(rhs_v / den_v).is_polynomial(t))})
rep['numeric_spot'] = [{k: str(v) for k, v in x.items()} for x in spot]
rep['diagonal_twojet_nogo'] = (not rep['remainder_is_zero'])

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('remainder_is_zero', rep['remainder_is_zero'])
print('remainder', rep['polynomial_division_remainder'][:300])
print('beta0', rep['beta0'][:200])
print('nogo', rep['diagonal_twojet_nogo'])
print('OUT', OUT)
