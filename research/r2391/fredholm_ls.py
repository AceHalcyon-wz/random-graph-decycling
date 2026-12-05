# -*- coding: utf-8 -*-
"""
R2391-A (arc E): the exact Fredholm-determinant form of the site-bond loop series
on C_n, and a no-go for the naive determinant-quotient form.

Object: q(z) = z^3 - (2lam+1) z^2 + lam(lam+1) z - lam^2, C = companion(q),
so tr(C^k) = Zt_k(lam) = tr(T^k) (the 1-oriented site-bond partition function).
With lam_1 = rho(T) the Perron root, LS_k = Zt_k / lam_1^k.

Exact statement (PROVED, finite k, no o(1)):
    -log det(I - x C)        = sum_{k>=1} x^k Zt_k(lam)/k
    -log det(I - (x/lam_1) C) = sum_{k>=1} x^k LS_k / k
hence the loop series is the log-derivative of a 3x3 Fredholm determinant; its
convergence radius is min_j |lam_1/mu_j| = 1/max_{j>=2}|r_j| >= 1 by
Perron-Frobenius (T primitive), so lim (1/n) log LS_n = 0 is read off from the
smallest-modulus zero of a finite determinant (algebraic, not an estimate).

No-go: the determinant-QUOTIENT form det(I - R^n)/det(I - R) with
R = diag(r_2, r_3) (floated in R2352-A(vi)) is NOT equal to LS_n = 1 + r_2^n + r_3^n:
its numerator has the wrong sign pattern (1,-1,-1,+1) and an extra (r_2 r_3)^n term.
We report the exact residual polynomial and reject it at lam in {5,20}.

Discriminative controls: correct -log det accepted; >=4 wrong forms rejected.
No cavity / beta* inputs; lam_1 only via the algebraic rescaling x -> x/lam_1.
"""
import json
import os

import sympy as sp

x, lam = sp.symbols('x lam')
N = 12


def companion():
    e1, e2, e3 = 2 * lam + 1, lam * (lam + 1), lam ** 2
    return sp.Matrix([[0, 0, e3], [1, 0, -e2], [0, 1, e1]]), (e1, e2, e3)


def main():
    out = {'meta': {'claim': '-log det(I-xC) = sum_{k>=1} x^k Zt_k/k exactly; '
                             'det(I-R^n)/det(I-R) quotient form is NOT LS_n',
                     'engines': ['sympy companion trace', 'sympy -log det series',
                                 'exact q-root numeric at lam=5,20'],
                     'no_cavity_inputs': True},
           'fredholm': [], 'quotient_nogo': {}, 'controls': {}, 'summary': {}}

    C, (e1, e2, e3) = companion()
    detC = sp.expand((sp.eye(3) - x * C).det())
    ser = sp.series(-sp.log(detC), x, 0, N + 1).removeO()
    fred_ok = True
    for k in range(1, N + 1):
        zt = sp.expand(sp.trace(C ** k))
        coef = sp.expand(ser.coeff(x, k))
        ok = sp.simplify(coef - zt / k) == 0
        fred_ok &= bool(ok)
        out['fredholm'].append({'k': k, 'coeff_equals_Zt_over_k': bool(ok),
                                'Zt_degree': int(sp.Poly(zt, lam).degree())})
    print('FREDHOLM all_ok=', fred_ok, flush=True)

    # discriminative controls on the level of the power series
    ctrl = {}
    s_wrong1 = sp.series(sp.log(detC), x, 0, N + 1).removeO()     # missing minus
    s_wrong2 = sp.series(-sp.log(sp.expand((sp.eye(3) + x * C).det())), x, 0, N + 1).removeO()
    s_wrong3 = sp.series(1 / detC - 1, x, 0, N + 1).removeO()      # zeta - 1 instead of log
    s_wrong4 = sp.series(-sp.log(detC), x, 0, N + 1).removeO().diff(x) * x  # x d/dx, drops 1/k
    for tag, s in (('missing_minus', s_wrong1), ('plus_xC', s_wrong2),
                   ('zeta_minus_1', s_wrong3), ('drop_1_over_k', s_wrong4)):
        ctrl[tag] = 1 if any(sp.simplify(sp.expand(s).coeff(x, k) - ser.coeff(x, k)) != 0
                             for k in range(1, N + 1)) else 0
    # C5: use the 4x4 T companion (with the zero root) instead of 3x3 C
    T = sp.Matrix([[1, lam, 0, 0], [1, 0, lam, lam], [1, 0, lam, lam], [1, 0, 0, lam]])
    detT = sp.expand((sp.eye(4) - x * T).det())
    sT = sp.series(-sp.log(detT), x, 0, N + 1).removeO()
    # T has a fourth (zero) eigenvalue, so det(I-xT)=det(I-xC) identically:
    # this control is structurally degenerate, mark SKIP (not a rejection).
    ctrl['four_state_T'] = ('SKIP_degenerate_zero_root'
                            if sp.expand(detT - detC) == 0 else
                            (1 if any(sp.simplify(sT.coeff(x, k) - ser.coeff(x, k)) != 0
                                      for k in range(1, N + 1)) else 0))
    rejected = sum(v for v in ctrl.values() if isinstance(v, int))
    skipped = sum(1 for v in ctrl.values() if isinstance(v, str))
    out['controls'] = {'correct_fredholm_accepted': bool(fred_ok),
                       'wrong_forms_rejected': rejected,
                       'wrong_forms_total': len(ctrl) - skipped,
                       'degenerate_skipped': skipped,
                       'detail': {k: str(v) for k, v in ctrl.items()}}
    print('CONTROLS', json.dumps(out['controls']), flush=True)

    # quotient-form no-go at lam=5,20
    ev = {}
    for lv in (5, 20):
        q = sp.Poly(sp.expand(lam ** 3 - (2 * lam + 1) * lam ** 2
                              + lam * (lam + 1) * lam - lam ** 2)
                    .subs(lam, lam), lam)  # placeholder, unused
        poly = sp.Poly(sp.Rational(1) * sp.expand(
            lam ** 3 - (2 * lam + 1) * lam ** 2 + lam * (lam + 1) * lam - lam ** 2), lam)
        # roots of q(z) at this lam
        qz = sp.Poly([1, -(2 * lv + 1), lv * (lv + 1), -(lv ** 2)],
                     sp.Symbol('z'))
        rts = sp.nroots(qz, n=30, maxsteps=200)
        mus = [complex(r) for r in rts]
        l1 = max(abs(z) for z in mus)
        rr = [z / l1 for z in mus if abs(z) < l1 - 1e-9]
        rows = []
        for n in range(3, 11):
            ls = 1 + sum(z ** n for z in rr)
            quot = ((1 - rr[0] ** n) * (1 - rr[1] ** n)
                    / ((1 - rr[0]) * (1 - rr[1]))) if len(rr) == 2 else None
            rows.append({'n': n, 'LS': float(abs(ls)),
                         'quotient': None if quot is None else float(abs(quot)),
                         'residual': None if quot is None else float(abs(ls - quot))})
        ev[str(lv)] = {'lam_1_abs': float(l1), 'r2_r3': [complex(round(z.real, 9), round(z.imag, 9))
                                                         for z in rr],
                       'rows': rows,
                       'all_residuals_nonzero': all(r['residual'] is not None and r['residual'] > 1e-9
                                                    for r in rows)}
    out['quotient_nogo'] = ev
    # exact algebraic residual of the quotient form at n=1:
    # LS_1 = 1 + r2 + r3, quotient_1 = 1, hence the sign mismatch r2+r3.
    r2, r3 = sp.symbols('r2 r3')
    res_exact = sp.factor((1 + r2 + r3) - 1)
    out['quotient_nogo_n1_residual_symbolic'] = str(res_exact)
    print('QUOTIENT_NOGO', json.dumps({k: v['all_residuals_nonzero'] for k, v in ev.items()}),
          'n=1 residual', res_exact, flush=True)

    out['summary'] = {
        'fredholm_all_k_equal': bool(fred_ok), 'k_range': [1, N],
        **{k: v for k, v in out['controls'].items() if k != 'detail'},
        'quotient_form_rejected_at': list(ev.keys()),
        'quotient_form_all_rejected': all(v['all_residuals_nonzero'] for v in ev.values()),
    }
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                        'decycling_results', 'finiten', 'r2391_fredholm_ls.json')
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', path, flush=True)


if __name__ == '__main__':
    main()
