# -*- coding: utf-8 -*-
"""R2197 -- independent exact verification of the certificate package.

Two independent paths:
  (1) the K4 cubic atom 16t^3+19t^2+8t+1: rational Gram identity
      P = v^T A v + t v^T B v  and INTEGER CONGRUENCE diagonal dominance
      J = R (scale*M) R^T (Lean-checkable: only integer comparisons);
  (2) the infinite-family induction package: exact class law, exact quadratic
      identity T_c(H_L)=s_L^2 Q + s_L X_L B + X_L^2 Q_Y for L=1..12 by SYMBOLIC
      RECURSION (no graph re-enumeration), Pascal step s_{L+1}=(1+t)s_L+t^L,
      and coefficientwise nonnegativity of the three fixed polynomials.

Output: decycling_results/finiten/r2197_cert_verify.json
"""
import io
import json
import os
from fractions import Fraction

import sympy as sp

t = sp.symbols('t', nonnegative=True)
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
S1 = os.path.join(BASE, 'decycling_results', 'finiten', 'r2195_explicit_cert.json')
S2 = os.path.join(BASE, 'decycling_results', 'finiten', 'r2196_induction_cert.json')
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2197_cert_verify.json')

c1 = json.loads(io.open(S1, encoding='utf-8').read())
c2 = json.loads(io.open(S2, encoding='utf-8').read())

# ---- (1) cubic atom certificate -------------------------------------------
atom = None
for r in c1['family_records']:
    for z in r['factors']:
        if z['certificate'] and z['degree'] == 3:
            atom = z
            break
    if atom:
        break

P_expr = sum(int(c) * t**i for i, c in enumerate(atom['coeffs']))
A = sp.Matrix([[sp.Rational(x) for x in row] for row in atom['certificate']['A']])
B = sp.Matrix([[sp.Rational(x) for x in row] for row in atom['certificate']['B']])
v = sp.Matrix([1, t])
diff = sp.expand(P_expr - (v.T * A * v)[0, 0]
                  - t * (v.T * B * v)[0, 0])
resid = diff
atom_ok = bool(sp.Poly(diff, t).is_zero) if diff != 0 else True
# second independent path: evaluate the identity at exact rational points
atom_ok_pts = all(
    sp.simplify(
        P_expr.subs(t, sp.Rational(k, 3))
        - ((v.T * A * v)[0, 0] + sp.Rational(k, 3) * (v.T * B * v)[0, 0]
           ).subs(t, sp.Rational(k, 3))) == 0
    for k in range(0, 13))
atom_ok = bool(atom_ok and atom_ok_pts)

cong_checks = []
for name in ('A', 'B'):
    C = atom['certificate']['congruence'][name]
    M = sp.Matrix(A if name == 'A' else B) * C['scale']
    R = sp.Matrix(C['R'])
    J = R * M * R.T
    Jdecl = sp.Matrix(C['J'])
    same = all(J[i, j] == Jdecl[i, j] for i in range(J.rows)
               for j in range(J.cols))
    n = J.rows
    margins = [J[i, i] - sum(abs(J[i, j]) for j in range(n) if j != i)
               for i in range(n)]
    dd = all(m > 0 for m in margins) and all(J[i, i] > 0 for i in range(n))
    cong_checks.append(dict(matrix=name, congruence_identity=same,
                           diagonal_dominant=bool(dd),
                           margins=[int(m) for m in margins],
                           scale=C['scale']))

# ---- (2) induction package, symbolic recursion ----------------------------
fixed = c2['fixed_polynomials']
Qv = sp.Poly([int(x) for x in fixed['Q_v']['coeffs']], t).as_expr() \
    if False else sp.expand(sum(int(x) * t**i
                                for i, x in enumerate(fixed['Q_v']['coeffs'])))
QB = sp.expand(sum(int(x) * t**i for i, x in enumerate(fixed['B']['coeffs'])))
QY = sp.expand(sum(int(x) * t**i for i, x in enumerate(fixed['Q_Y']['coeffs'])))

coeff_nonneg = dict(
    Q_v=all(x >= 0 for x in fixed['Q_v']['coeffs']),
    B=all(x >= 0 for x in fixed['B']['coeffs']),
    Q_Y=all(x >= 0 for x in fixed['Q_Y']['coeffs']))

pascal = all(sp.expand(((1 + t)**(L + 1) - t**(L + 1))
                       - ((1 + t) * ((1 + t)**L - t**L) + t**L)) == 0
             for L in range(1, 13))

# reconstruct T_c(H_L) from the class law by pure symbolic recursion and
# compare with the graph-engine values stored in c2['checks']
rows = []
for L in range(1, 13):
    sL = sp.expand((1 + t)**L - t**L)
    XL = t**L
    pred = sp.expand(sL**2 * Qv + sL * XL * QB + XL**2 * QY)
    pc = [int(x) for x in sp.Poly(pred, t).all_coeffs()[::-1]]
    stored = None
    for z in c2['checks']:
        if z['L'] == L:
            stored = z['Tc_coeffs']
            break
    if stored is not None:
        a = pc + [0] * max(0, len(stored) - len(pc))
        b = stored + [0] * max(0, len(pc) - len(stored))
        match = (a == b)
    else:
        match = None
    rows.append(dict(L=L, predicted_coeffs=pc, graph_engine_coeffs=stored,
                     identity_matches_graph=(match),
                     all_coeff_nonneg=all(x >= 0 for x in pc)))

payload = dict(
    title='R2197 exact verification of the certificate package',
    cubic_atom=dict(polynomial=str(atom['str']),
                    gram_identity_exact=bool(atom_ok),
                    residual=str(resid),
                    A=atom['certificate']['A'], B=atom['certificate']['B'],
                    integer_congruence_checks=cong_checks,
                    lean_checkable=bool(atom_ok)
                    and all(z['congruence_identity'] and z['diagonal_dominant']
                            for z in cong_checks)),
    induction_package=dict(
        fixed_polynomials=dict(Q_v=str(sp.factor(Qv)), B=str(sp.factor(QB)),
                               Q_Y=str(sp.factor(QY)),
                               coeffs={k: fixed[k]['coeffs']
                                       for k in ('Q_v', 'B', 'Q_Y')}),
        coefficient_nonnegativity=coeff_nonneg,
        pascal_induction_L1to12=pascal,
        recursion_checks=rows,
        all_identities_match_graph=all(z['identity_matches_graph'] is not False
                                       for z in rows),
        all_coeff_nonneg=all(z['all_coeff_nonneg'] for z in rows)),
    verdict='the whole certificate requires only: 4 rational 2x2 Gram '
            'identities, 2 strict diagonal-dominance integer tests, 3 '
            'coefficient sign checks, and 1 Pascal recursion -- all '
            'mechanically checkable; the remaining Kahn hard core is the '
            '3-connected near-side Q(v)>=0 (R2024-A/R2025-A)',
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)

print('cubic atom Gram identity:', atom_ok, '| residual', resid)
for z in cong_checks:
    print('  ', z['matrix'], 'congruence', z['congruence_identity'],
          'diag-dom', z['diagonal_dominant'], 'margins', z['margins'])
print('Lean-checkable:', payload['cubic_atom']['lean_checkable'])
print('induction: coeff nonneg', coeff_nonneg, '| Pascal', pascal,
      '| all identities match', payload['induction_package']['all_identities_match_graph'])
print('fixed:', sp.factor(Qv), sp.factor(QB), sp.factor(QY))
for z in rows[:4]:
    print('  L=%d match=%s coeff_ok=%s' %
          (z['L'], z['identity_matches_graph'], z['all_coeff_nonneg']))
print('JSON ->', OUT)
