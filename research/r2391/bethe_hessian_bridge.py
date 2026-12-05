# -*- coding: utf-8 -*-
"""
R2391-A (arc C): exact bridge between the Bethe-Hessian and the degree-weighted
forest generating function.

H(r,G) = D - I - r A + r^2 I            (Bethe-Hessian of BLM / McKenzie)
M_G(u) = diag(y_v(u)) + u L_G,  y_v(u) = (1-u)(1-(d_v-1)u)

Claim (exact matrix identity, finite n, all simple graphs):
    M_G(u) = u^2 H(1/u, G)
    det M_G(u) = u^{2n} det H(1/u, G)
                = sum_{F forest} u^{|F|} prod_{C in pi(F)} sum_{v in C} y_v(u)

Consequences:
  * the Ihara/Bass determinant det(I-uB) is exactly (1-u^2)^{m-n} times the
    Bethe-Hessian determinant (known), which is ALSO an explicitly signed POSITIVE
    forest sum (new bi-graded reading);
  * the smallest positive zero u_* of det(I-uB) equals 1/r_* where r_* is the
    largest positive zero of det H(r,G); on d-regular graphs r_* = d-1 = rho(B),
    hence the cancellation exponent log(d-1) = log kappa is read off from the
    Bethe-Hessian spectrum;
  * the Bethe-Hessian is the Hessian of the Bethe variational problem, so this
    gives a finite-n exact interface between the BP-gauge side and the arboreal-gas
    forest side (a gauge conversion, not an estimate).

Discriminative controls: correct identity accepted; >=5 deliberately wrong
variants rejected. Exact sympy matrix equality + exact rational point checks.
No cavity / beta* / theta_RS inputs.
"""
import json
import os
import sys
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_double_graded import sym_graph, yvec, graph_battery, forest_sum, detM_poly, hashimoto, detB_poly  # noqa: E402

u, r = sp.symbols('u r')


def H_matrix(edges, n, rval, variant='correct'):
    d, A, L = sym_graph(edges, n)
    D = sp.diag(*d)
    I = sp.eye(n)
    if variant == 'correct':
        return D - I - rval * A + rval ** 2 * I
    if variant == 'no_minus_I':
        return D - rval * A + rval ** 2 * I
    if variant == 'plus_A':
        return D - I + rval * A + rval ** 2 * I
    if variant == 'wrong_r2':
        return D - I - rval * A - rval ** 2 * I
    if variant == 'scalar_u':
        return D - I - u * A + u ** 2 * I       # r = u instead of 1/u
    raise ValueError(variant)


def matrix_residual(edges, n, rval, yv, variant='correct', prefactor=None):
    d, A, L = sym_graph(edges, n)
    M = sp.diag(*yv) + u * L
    H = H_matrix(edges, n, rval, variant)
    pf = u ** 2 if prefactor is None else prefactor
    return sp.simplify(M - pf * H)


def main():
    out = {'meta': {'claim': 'M_G(u) = u^2 H(1/u,G) exactly; det M_G = u^{2n} det H(1/u,G) '
                             '= degree-weighted all-minors forest sum',
                     'engines': ['sympy exact matrix equality', 'sympy cancel determinant',
                                 '2^m forest enumeration (arc A engine)', 'exact rational points'],
                     'no_cavity_inputs': True},
           'graphs': [], 'controls': {}, 'summary': {}}

    accepted = rejected = 0
    all_matrix_zero = True
    all_det_zero = True
    all_enum_zero = True
    rational_ok = True

    for name, edges, n in graph_battery():
        m = len(edges)
        d, A, L = sym_graph(edges, n)
        yv = yvec(d, 'correct')
        rec = {'name': name, 'n': n, 'm': m}

        # exact matrix identity M_G(u) = u^2 H(1/u, G)
        R = matrix_residual(edges, n, 1 / u, yv)
        mat_zero = all(sp.simplify(R[i, j]) == 0 for i in range(n) for j in range(n))
        rec['matrix_identity_residual_zero'] = bool(mat_zero)
        all_matrix_zero &= mat_zero

        # determinant identity det M_G = u^{2n} det H(1/u)
        detM = detM_poly(L, yv, n)
        detH = sp.cancel(H_matrix(edges, n, 1 / u).det(method='berkowitz'))
        det_res = sp.cancel(detM - u ** (2 * n) * detH)
        rec['determinant_identity_residual'] = str(det_res)
        all_det_zero &= (det_res == 0)

        # forest sum (independent combinatorial engine, reused from arc A)
        if m <= 16:
            fs = forest_sum(edges, n, yv)
            enum_res = sp.expand(fs - detM)
            rec['forest_sum_residual'] = str(enum_res)
            all_enum_zero &= (enum_res == 0)

        # discriminative controls: deliberately wrong variants must be nonzero
        ctrl = {}
        for var in ('no_minus_I', 'plus_A', 'wrong_r2', 'scalar_u'):
            Rw = matrix_residual(edges, n, 1 / u, yv, variant=var)
            ctrl['H_' + var] = 0 if all(sp.simplify(Rw[i, j]) == 0
                                       for i in range(n) for j in range(n)) else 1
        # wrong prefactor u instead of u^2
        Rw = matrix_residual(edges, n, 1 / u, yv, prefactor=u)
        ctrl['prefactor_u'] = 0 if all(sp.simplify(Rw[i, j]) == 0
                                      for i in range(n) for j in range(n)) else 1
        # wrong y_v (constant 1) in the determinant identity
        detMw = detM_poly(L, yvec(d, 'const1'), n)
        ctrl['y_const1'] = 0 if sp.cancel(detMw - u ** (2 * n) * detH) == 0 else 1
        rec['controls_rejected'] = sum(ctrl.values())
        rec['controls_detail'] = ctrl
        rejected += sum(ctrl.values())
        accepted += 1

        # exact rational point check of the matrix identity
        pts = []
        for p, q in ((1, 5), (1, 3), (2, 5), (3, 7)):
            us, rs = sp.Rational(p, q), sp.Rational(q, p)
            yvv = [(1 - us) * (1 - (dd - 1) * us) for dd in d]
            Mq = sp.diag(*yvv) + us * L
            Hq = H_matrix(edges, n, rs)
            Rq = sp.simplify(Mq - us ** 2 * Hq)
            ok = all(sp.simplify(Rq[i, j]) == 0 for i in range(n) for j in range(n))
            pts.append({'u': '%d/%d' % (p, q), 'ok': bool(ok)})
        rec['rational_points'] = pts
        rational_ok &= all(x['ok'] for x in pts)

        # Bethe-Hessian zero r_* vs 1/u_* (rho(B))
        B, _ = hashimoto(edges, n)
        detB = detB_poly(B)
        pB = sp.Poly(detB, u)
        rts = sp.nroots(pB, n=15, maxsteps=200) if pB.degree() <= 20 else []
        posu = [float(sp.re(z)) for z in rts
                if abs(sp.im(z)) < sp.Float('1e-14') and float(sp.re(z)) > 1e-10]
        rec['u_star'] = round(min(posu), 9) if posu else None
        rec['r_star_from_u'] = round(1 / min(posu), 9) if posu else None
        # det H(r) has a zero at r = 1/u_star
        if posu:
            r0 = sp.Rational(round(1 / min(posu) * 10 ** 9), 10 ** 9)
            Hv = H_matrix(edges, n, r0).det()
            rec['detH_at_r_star_abs'] = float(abs(complex(Hv.evalf(20))))
        out['graphs'].append(rec)
        print('[%s] mat=%s det=%s enum=%s ctrl=%d/6 frac=%s u*=%s'
              % (name, mat_zero, det_res == 0,
                 rec.get('forest_sum_residual', 'SKIP') in ('0',),
                 rec['controls_rejected'], all(x['ok'] for x in pts), rec['u_star']), flush=True)

    out['controls'] = {'correct_identities_accepted': accepted,
                       'wrong_variants_rejected_total': rejected,
                       'wrong_variants_total': 6 * accepted}
    out['summary'] = {
        'graphs_total': len(out['graphs']),
        'matrix_identity_all_zero': bool(all_matrix_zero),
        'determinant_identity_all_zero': bool(all_det_zero),
        'forest_sum_all_zero': bool(all_enum_zero),
        'rational_points_all_ok': bool(rational_ok),
        **out['controls'],
    }
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                        'decycling_results', 'finiten', 'r2391_bethe_hessian_bridge.json')
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', path, flush=True)


if __name__ == '__main__':
    main()
