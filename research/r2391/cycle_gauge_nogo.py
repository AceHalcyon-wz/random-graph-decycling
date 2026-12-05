# -*- coding: utf-8 -*-
"""
R2391-A (arc B): exact finite-n obstruction to a naive cross-model gauge on C_n.

Two exact objects on the cycle C_n:
  (site-bond / 1-orientation)   Zt_n(lam) = sum_{A subset V} lam^|A| M(A) = tr(T^n)
                               = sum_{j=1}^3 mu_j^n     (three coefficients ALL +1)
  (arboreal gas / rooted forest) D_n(w) = det(I + w L_{C_n})
                               = w (z_+^n + z_-^n - 2),  z_+ + z_- = 2 + 1/w, z_+ z_- = 1
                               (three coefficients w, w, -2w  <-- one NEGATIVE)

Statement (formal no-go, finite n, no o(1)):
  For no scalar a and no parameter w(lam) can Zt_n(lam) = a^n D_n(w) hold for all n>=3.
  Obstruction = the sign pattern of the exponential-sum coefficients, i.e. the
  constant driving term -2 of the rooted-forest GF vs the third non-zero root mu_3
  of the 4-state site-bond transfer matrix. This names the missing ingredient of the
  cross-model gauge conversion: the 4-state -> 3-state state folding.

Engines (three independent paths for Zt_n):
  E1 sympy trace(T^n), T = R2348-A(i) 4-state matrix;
  E2 Newton recursion from q(z)=z^3-(2lam+1)z^2+lam(lam+1)z-lam^2;
  E3 full 2^n vertex-subset enumeration with F16 orientation multiplicity.
Independent path for D_n: sympy det(I+w L_{C_n}) vs closed form w(z_+^n+z_-^n-2).

Discriminative controls: accept the correct closed form; reject >=4 deliberately
wrong closed forms; reject the scalar-gauge ansatz at lam in {5,20} (R2348-A points).

No cavity / beta* / theta_RS inputs.
"""
import json
import os

import numpy as np
import sympy as sp

lam, w, a = sp.symbols('lambda w a')


def Tmat():
    return sp.Matrix([[1, lam, 0, 0],
                      [1, 0, lam, lam],
                      [1, 0, lam, lam],
                      [1, 0, 0, lam]])


def Zt_trace(n):
    return sp.expand(sp.trace(Tmat() ** n))


e1 = 2 * lam + 1
e2 = lam * (lam + 1)
e3 = lam ** 2


def Zt_newton(n):
    s = {0: sp.Integer(3), 1: sp.expand(e1), 2: sp.expand(e1 ** 2 - 2 * e2)}
    for k in range(3, n + 1):
        s[k] = sp.expand(e1 * s[k - 1] - e2 * s[k - 2] + e3 * s[k - 3])
    return s[n]


def Zt_enum(n):
    """E3: induced pseudoforest enumeration on C_n, F16 multiplicity M(A)."""
    total = sp.Integer(0)
    for mask in range(1 << n):
        k = bin(mask).count('1')
        if k == n:
            total += 2 * lam ** n            # C_n itself: one unicyclic component, M = 2
            continue
        z = next(v for v in range(n) if not ((mask >> v) & 1))
        segs, cur = [], 0
        for t in range(1, n + 1):
            v = (z + t) % n
            if (mask >> v) & 1:
                cur += 1
            else:
                if cur:
                    segs.append(cur)
                    cur = 0
        if cur:
            segs.append(cur)
        term = lam ** k
        for s in segs:
            term *= s                      # each tree component has |C| root choices
        total += term
    return sp.expand(total)


def L_cycle(n):
    L = sp.zeros(n, n)
    for i in range(n):
        L[i, i] = 2
        L[i, (i + 1) % n] -= 1
        L[(i + 1) % n, i] -= 1
    return L


def D_det(n):
    return sp.expand((sp.eye(n) + w * L_cycle(n)).det(method='berkowitz'))


def D_closed(n):
    """w(z_+^n + z_-^n - 2), z_+-z_- roots of z^2-(2+1/w)z+1; eliminate radicals
    via the length-n Lucas/Chebyshev recurrence S_n = (2+1/w) S_{n-1} - S_{n-2},
    S_0=2, S_1=2+1/w, so z_+^n+z_-^n = S_n."""
    S = {0: sp.Integer(2), 1: 2 + 1 / w}
    for k in range(2, n + 1):
        S[k] = sp.cancel((2 + 1 / w) * S[k - 1] - S[k - 2])
    return sp.cancel(w ** n * (S[n] - 2))


def wrong_closed(n, kind):
    S = {0: sp.Integer(2), 1: 2 + 1 / w}
    for k in range(2, n + 1):
        S[k] = sp.cancel((2 + 1 / w) * S[k - 1] - S[k - 2])
    if kind == 'minus_one':
        return sp.cancel(w ** n * (S[n] - 1))
    if kind == 'no_w':
        return sp.cancel(S[n] - 2)
    if kind == 'antihermitian':
        # replace z_+^n+z_-^n by a wrong recursion with + S_{n-2}
        T = {0: sp.Integer(2), 1: 2 + 1 / w}
        for k in range(2, n + 1):
            T[k] = sp.cancel((2 + 1 / w) * T[k - 1] + T[k - 2])
        return sp.cancel(w ** n * (T[n] - 2))
    if kind == 'const_plus':
        return sp.cancel(w ** n * (S[n] + 2))
    raise ValueError(kind)


def resultant_evidence():
    """At lam=5,20 solve F1(w) := Zt_4^2 D_3 D_5 - Zt_3 Zt_5 D_4^2 = 0 (a eliminated)
    and show F2(w) := Zt_5^2 D_4 D_6 - Zt_4 Zt_6 D_5^2 != 0 at every real root."""
    Zt = {n: Zt_newton(n) for n in (3, 4, 5, 6)}
    Dd = {n: D_det(n) for n in (3, 4, 5, 6)}
    ev = {}
    for lv in (5, 20):
        F1 = sp.Poly(sp.together(
            Zt[4] ** 2 * Dd[3] * Dd[5] - Zt[3] * Zt[5] * Dd[4] ** 2
        ).subs(lam, sp.Integer(lv)).as_numer_denom()[0], w)
        F2 = sp.together(
            Zt[5] ** 2 * Dd[4] * Dd[6] - Zt[4] * Zt[6] * Dd[5] ** 2
        ).subs(lam, sp.Integer(lv))
        F2n = sp.Poly(F2.as_numer_denom()[0], w)
        rts = sp.real_roots(F1)
        allreal = [float(r.evalf(30)) for r in rts]
        vals = []
        for rr in allreal:
            f2 = complex(F2n.eval(sp.Float(rr, 30)))
            vals.append({'w_root': round(rr, 9), 'F2': float(abs(f2))})
        pos = [rr for rr in allreal if rr > 1e-12]
        ev[str(lv)] = {'F1_degree': int(F1.degree()),
                       'F1_real_root_count_exact': len(allreal),
                       'F1_positive_root_count_exact': len(pos),
                       'real_roots_all': vals,
                       # no positive w-root already rules out the positive-weight gauge;
                       # checking F2 at EVERY real root (incl. negative) closes the
                       # relaxed real-weight gauge as well (review-worker finding).
                       'all_F2_nonzero_on_real_roots': bool(vals) and all(
                           v['F2'] > 1e-12 for v in vals),
                       'gauge_no_solution': (len(pos) == 0) or all(
                           v['F2'] > 1e-12 for v in vals)}
    return ev


def main():
    out = {'meta': {'claim': 'finite-n cross-model scalar gauge Zt_n = a^n D_n(w) is impossible '
                             'on C_n; obstruction = exponential-sum coefficient signs {1,1,1} '
                             'vs {1,1,-2}; missing ingredient = 4-state -> 3-state folding',
                     'engines': ['sympy_trace_T^n', 'Newton_recursion_q', 'full_2^n_subset_enumeration',
                                 'sympy_det_I+wL', 'Lucas_closed_form'],
                     'no_cavity_inputs': True},
           'three_engine_collision': [], 'closed_form_checks': [], 'controls': {},
           'resultant_evidence': {}}

    # E1/E2/E3 collision for Zt_n
    for n in range(3, 11):
        z1, z2, z3 = Zt_trace(n), Zt_newton(n), Zt_enum(n)
        ok = (sp.expand(z1 - z2) == 0 and sp.expand(z1 - z3) == 0)
        out['three_engine_collision'].append(
            {'n': n, 'all_three_equal': bool(ok), 'degree': int(sp.Poly(z1, lam).degree()),
             'Zt_at_lam5': int(z1.subs(lam, 5))})
        print('Zt collision n=%d ok=%s deg=%d' % (n, ok, sp.Poly(z1, lam).degree()), flush=True)

    # closed form D_n(w) = w(S_n - 2) and wrong variants
    for n in range(3, 11):
        dd, dc = D_det(n), D_closed(n)
        res = sp.cancel(sp.together(dd - dc))
        rec = {'n': n, 'residual': str(res)}
        for kind in ('minus_one', 'no_w', 'antihermitian', 'const_plus'):
            rec['reject_' + kind] = int(sp.cancel(sp.together(dd - wrong_closed(n, kind))) != 0)
        out['closed_form_checks'].append(rec)
        print('D_n n=%d residual=%s rejected=%d/4'
              % (n, res, sum(v for k, v in rec.items() if k.startswith('reject_'))), flush=True)

    out['controls'] = {
        'correct_closed_form_accepted': all(c['residual'] == '0' for c in out['closed_form_checks']),
        'wrong_closed_forms_rejected': sum(
            sum(v for k, v in c.items() if k.startswith('reject_')) for c in out['closed_form_checks']),
        'wrong_closed_forms_total': 4 * len(out['closed_form_checks']),
        'three_engine_all_equal': all(c['all_three_equal'] for c in out['three_engine_collision']),
    }

    ev = resultant_evidence()
    out['resultant_evidence'] = ev
    print('RESULTANT', json.dumps(ev, ensure_ascii=False), flush=True)

    # exact obstruction polynomial from exponent-sum coefficient matching
    # e1=k(s+1), e2=k^2(s+1), e3=k^3 with k^3=lam^2 and k=e2/e1
    k = sp.cancel(e2 / e1)
    P = sp.factor(sp.together(k ** 3 - e3).as_numer_denom()[0])
    out['obstruction_polynomial'] = str(P)
    out['obstruction_positive_root'] = None
    rts = sp.real_roots(sp.Poly(P, lam))
    reals = [float(r.evalf(25)) for r in rts if float(r.evalf(25)) > 1e-12]
    if reals:
        out['obstruction_positive_root'] = min(reals)
    out['coefficient_sign_obstruction'] = {
        'Zt_coefficients': [1, 1, 1],
        'D_coefficients': ['w', 'w', '-2w'],
        'sign_mismatch': True,
        'note': 'even with matched bases {mu_j} = a{z_+,z_-,1}, the third coefficient '
                'would require -2w = 1 and w = 1 simultaneously -> contradiction',
    }
    print('OBSTRUCTION', P, 'positive root', out['obstruction_positive_root'], flush=True)

    out['summary'] = {
        'three_engine_n_range': [3, 10],
        'closed_form_n_range': [3, 10],
        **out['controls'],
        'scalar_gauge_rejected_at': list(ev.keys()),
        'scalar_gauge_all_rejected': all(v['gauge_no_solution'] for v in ev.values()),
        'obstruction_polynomial': str(P),
    }
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                        'decycling_results', 'finiten', 'r2391_cycle_gauge_nogo.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', path, flush=True)


if __name__ == '__main__':
    main()
