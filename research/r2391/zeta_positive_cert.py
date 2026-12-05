# -*- coding: utf-8 -*-
"""
R2391-A (arc D): an explicit coefficient-positivity witness for the loop-series
prototype zeta_G(u) = 1/det(I - u B_G).

Motivation: the review worker narrowed arc A because det M_G(u), after
substituting y_v(u), has negative single-variable coefficients. The object that
enters a loop series is however the INVERSE determinant (the Ihara zeta), whose
Taylor coefficients are governed by an exact positive recursion.

Structural statement (PROVED, one line):
    zeta_G(u) = 1/det(I-uB) = exp( sum_{j>=1} u^j tr(B^j)/j )
    =>  k c_k = sum_{j=1}^k tr(B^j) c_{k-j},  c_0 = 1,
    and tr(B^j) >= 0 (B is a nonnegative integer matrix, counting non-backtracking
    closed walks of length j), hence by induction ALL c_k >= 0.
This is the exact "signed exponential sum -> explicitly positive sum" conversion:
det(I-uB) = prod_{[P]}(1-u^{|P|}) has alternating-sign coefficients, while its
reciprocal has nonnegative ones, with no estimates and no cancellation slack.

Second (independent) engine: formal power-series inversion of det(I-uB).
Third engine: Bass folding zeta = (1-u^2)^{n-m} / det M_G(u), with det M_G the
degree-weighted all-minors forest sum (arc A).

Rate-level consequence: for 0 <= u < 1/rho(B),
    (1/n) log zeta_G(u) <= (2m/n) log( 1/(1 - u rho(B)) ),
so the exponent is controlled by rho(B), i.e. by the smallest positive zero of
det(I-uB) -- an algebraic readout, not an estimate.

Discriminative controls: >=4 deliberately wrong recursions / missing Euler
factors must be rejected. No cavity inputs.
"""
import json
import os
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_double_graded import (sym_graph, yvec, graph_battery, hashimoto,  # noqa: E402
                                detB_poly, detM_poly, u)

NTERM = 18


def zeta_by_trace(edges, n, N=NTERM):
    """Engine 1: exact recursion k c_k = sum_j tr(B^j) c_{k-j}, integer traces."""
    B, _ = hashimoto(edges, n)
    Bn = np.array(B.tolist(), dtype=object)
    k = Bn.shape[0]
    P = np.eye(k, dtype=object)
    tr = {}
    for j in range(1, N + 1):
        P = P.dot(Bn)
        tr[j] = int(np.trace(P))
    c = [sp.Integer(1)]
    for kk in range(1, N + 1):
        s = sum(tr[j] * c[kk - j] for j in range(1, kk + 1))
        c.append(sp.Integer(s) // kk if s % kk == 0 else sp.Rational(s, kk))
    return c, tr


def series_inv(poly, N=NTERM):
    """Engine 2: formal inversion of a polynomial with constant term 1."""
    P = sp.Poly(poly, u)
    pj = {j: sp.expand(P.coeff_monomial(u ** j))
          for j in range(1, min(int(P.degree()), N) + 1)}
    c = [sp.Integer(1)]
    for k in range(1, N + 1):
        s = sum(pj[j] * c[k - j] for j in pj if j <= k)
        c.append(sp.expand(-s))
    return c


def zeta_by_folding(detM, m, n, N=NTERM):
    """Engine 3: (1-u^2)^{n-m} / det M_G(u), expanded as a power series."""
    invM = series_inv(detM, N)
    e = n - m
    if e >= 0:
        F = sp.Poly(sp.expand((1 - u ** 2) ** e), u)
        fj = {j: F.coeff_monomial(u ** j) for j in range(0, min(int(F.degree()), N) + 1)}
    else:
        # negative exponent: invert (1-u^2)^{m-n} first, then multiply
        fj_poly = series_inv(sp.expand((1 - u ** 2) ** (-e)), N)
        fj = {j: fj_poly[j] for j in range(N + 1)}
    c = [sp.expand(sum(fj.get(j, 0) * invM[k - j] for j in range(k + 1)))
         for k in range(N + 1)]
    return c


def main():
    out = {'meta': {'claim': 'zeta_G(u)=1/det(I-uB) has all Taylor coefficients >=0 by the '
                             'exact recursion k c_k = sum_{j=1}^k tr(B^j) c_{k-j}; '
                             'Bass folding writes it as (1-u^2)^{n-m}/det M_G(u)',
                     'engines': ['integer_trace_recursion', 'formal_series_inversion',
                                 'Bass_folding_forest_determinant'],
                     'no_cavity_inputs': True},
           'graphs': [], 'summary': {}}
    all_pos = all_match = all_fold = True
    ctrl_rej = ctrl_tot = 0

    for name, edges, n in graph_battery():
        m = len(edges)
        d, A, L = sym_graph(edges, n)
        yv = yvec(d, 'correct')
        detB = detB_poly(hashimoto(edges, n)[0])
        detM = detM_poly(L, yv, n)

        c1, tr = zeta_by_trace(edges, n)
        c2 = series_inv(detB)
        c3 = zeta_by_folding(detM, m, n)
        eq12 = all(sp.simplify(c1[k] - c2[k]) == 0 for k in range(NTERM + 1))
        eq13 = all(sp.simplify(c1[k] - c3[k]) == 0 for k in range(NTERM + 1))
        nonneg = all(sp.simplify(c1[k]) >= 0 for k in range(NTERM + 1))
        all_pos &= nonneg
        all_match &= eq12
        all_fold &= eq13

        # discriminative controls. A control that coincides with the correct object
        # by a structural symmetry is marked SKIP, not counted as a rejection
        # (H5: vacuous controls must not be reported as passed gates).
        ctrl = {}

        def differs(seq):
            return 1 if any(sp.simplify(seq[k] - c1[k]) != 0
                            for k in range(NTERM + 1)) else 0

        # C1: drop the 1/k normalisation
        cw = [sp.Integer(1)]
        for k in range(1, NTERM + 1):
            cw.append(sum(tr[j] * cw[k - j] for j in range(1, k + 1)))
        ctrl['no_1_over_k'] = differs(cw)
        # C2 (non-degenerate): wrong initial value c_0 = 2
        cw0 = [sp.Integer(2)]
        for k in range(1, NTERM + 1):
            s = sum(tr[j] * cw0[k - j] for j in range(1, k + 1))
            cw0.append(sp.Rational(s, k) if s % k else sp.Integer(s // k))
        ctrl['wrong_initial_c0'] = differs(cw0)
        # C3 (non-degenerate): add +1 to every non-backtracking trace
        cwt = [sp.Integer(1)]
        for k in range(1, NTERM + 1):
            s = sum((tr[j] + 1) * cwt[k - j] for j in range(1, k + 1))
            cwt.append(sp.Rational(s, k) if s % k else sp.Integer(s // k))
        ctrl['perturbed_traces_plus1'] = differs(cwt)
        # C4 (non-degenerate): insert a spurious prime factor (1-u)
        ctrl['spurious_prime_factor'] = differs(series_inv(sp.expand(detB * (1 - u))))
        # C5: Bass folding with the Euler factor dropped (degenerate iff m=n)
        if m == n:
            ctrl['folding_missing_euler'] = 'SKIP_m_eq_n'
        else:
            ctrl['folding_missing_euler'] = differs(series_inv(detM))
        # C6: sign flip of u (degenerate when detB is even in u, e.g. even cycles)
        if sp.simplify(detB - detB.subs(u, -u)) == 0:
            ctrl['sign_of_u'] = 'SKIP_even_determinant'
        else:
            ctrl['sign_of_u'] = differs(series_inv(sp.expand(detB.subs(u, -u))))
        # C7: sign-flipped traces (degenerate when every nonzero trace has even j)
        if all(j % 2 == 0 for j in tr if tr[j] != 0):
            ctrl['sign_flipped_traces'] = 'SKIP_even_traces'
        else:
            cw2 = [sp.Integer(1)]
            for k in range(1, NTERM + 1):
                s = sum(((-1) ** j) * tr[j] * cw2[k - j] for j in range(1, k + 1))
                cw2.append(sp.Rational(s, k) if s % k else sp.Integer(s // k))
            ctrl['sign_flipped_traces'] = differs(cw2)
        rej_here = sum(v for v in ctrl.values() if isinstance(v, int))
        skip_here = sum(1 for v in ctrl.values() if isinstance(v, str))
        ctrl_rej += rej_here
        ctrl_tot += len(ctrl) - skip_here

        # rate-level bound: rho(B) and the explicit upper envelope
        Bn = np.array(hashimoto(edges, n)[0].tolist(), dtype=float)
        rho = float(max(abs(np.linalg.eigvals(Bn))))
        ub = []
        for uu in (0.1, 0.2, 0.3):
            if uu * rho < 1:
                zval = float(sum(float(c1[k]) * uu ** k for k in range(NTERM + 1)))
                bound = (2 * m / n) * float(np.log(1 / (1 - uu * rho)))
                ub.append({'u': uu, 'rho': round(rho, 9),
                           'log_zeta_over_n': round(float(np.log(max(zval, 1)) / n), 9),
                           'envelope': round(bound, 9),
                           'holds': bool(np.log(max(zval, 1)) / n <= bound + 1e-9)})

        rec = {'name': name, 'n': n, 'm': m,
               'first_20_zeta_coeffs': [int(c1[k]) for k in range(min(NTERM + 1, 20))]
               if all(sp.simplify(c1[k]).is_Integer for k in range(NTERM + 1)) else
               [str(c1[k]) for k in range(min(NTERM + 1, 20))],
               'min_coeff': int(min(sp.simplify(c1[k]) for k in range(NTERM + 1))),
               'engine_1_eq_engine_2': bool(eq12), 'engine_1_eq_engine_3': bool(eq13),
               'all_nonnegative': bool(nonneg), 'controls_rejected': rej_here,
               'controls_skipped': skip_here,
               'controls_detail': {k: str(v) for k, v in ctrl.items()},
               'rho_B': round(rho, 9), 'rate_bound': ub}
        out['graphs'].append(rec)
        print('[%s] pos=%s eq12=%s eq13=%s minc=%s ctrl=%d/%d rho=%.3f'
              % (name, nonneg, eq12, eq13, rec['min_coeff'], rej_here,
                 len(ctrl) - skip_here, rho), flush=True)

    out['summary'] = {
        'graphs_total': len(out['graphs']), 'series_terms': NTERM,
        'all_coefficients_nonnegative': bool(all_pos),
        'trace_recursion_equals_series_inversion': bool(all_match),
        'bass_folding_equals_both': bool(all_fold),
        'controls_rejected_total': ctrl_rej, 'controls_total': ctrl_tot,
        'rate_bound_holds_all': all(b['holds'] for g in out['graphs'] for b in g['rate_bound']),
    }
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                        'decycling_results', 'finiten', 'r2391_zeta_positive_cert.json')
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', path, flush=True)


if __name__ == '__main__':
    main()
