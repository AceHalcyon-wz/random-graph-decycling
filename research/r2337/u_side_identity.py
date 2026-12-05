# -*- coding: utf-8 -*-
"""R2346: (U)-side exact identities.

Checks, with sympy exact arithmetic:
 (1) A(kappa) = H2(kappa) - kappa*psi(log(c*kappa)),
     H2 = binary entropy, psi(beta)=sinh(beta)-beta.
 (2) A(kappa) = H2(kappa) - 2*kappa*int_0^{log(c kappa)} sinh^2(t/2) dt.
 (3) psi has zero even Taylor coefficients (orders 0,2,4,...,12 in beta).
 (4) At kappa0=1/c: A-H2 has zero 2-jet; third derivatives differ by -c^2.
 (5) Legendre duals of A and H2 share the 2-jet at beta0=log(c-1).
 (6) Gram/curvature identity on the triangle:
     d^2 log Z / dx_e dx_f = Cov(X_e,X_f) = -Q_ef/Z^2,
     with x_e=log w_e, Q_ef=N_e N_f - N_ef Z.
Writes u_side_identity.json.
"""
import json
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
c = sp.symbols('c', positive=True)
k = sp.symbols('kappa', positive=True)
b = sp.symbols('beta')


def H2(x):
    return sp.expand(-x*sp.log(x)-(1-x)*sp.log(1-x))


def A_closed(x):
    return sp.expand(x*sp.log(c)-(1-x)*sp.log(1-x)-c*x**2/2+1/(2*c))


def psi(y):
    return sp.sinh(y)-y


def main():
    rep = {'sympy': sp.__version__}

    # (1) A = H2 - kappa psi(log(c kappa))
    logck = sp.expand_log(sp.log(c*k), force=True)
    lam = c*k
    psi_algebraic = sp.expand((lam - 1/lam)/2 - logck)
    rhs1 = sp.expand(H2(k) - k*psi_algebraic)
    d1 = sp.expand_log(sp.expand(A_closed(k) - rhs1), force=True)
    rep['id1_A_equals_H2_minus_kpsi'] = sp.simplify(d1) == 0
    rep['id1_symbolic_log_residual'] = str(sp.simplify(d1))
    rep['id1_numeric_residuals'] = [
        str(sp.N((A_closed(k) - rhs1).subs({c: cv, k: kv}), 30))
        for cv, kv in [(3, sp.Rational(2, 5)), (4, sp.Rational(3, 7)),
                       (6, sp.Rational(1, 3)), (10, sp.Rational(9, 10)),
                       (sp.Rational(5, 2), sp.Rational(1, 2))]]

    # (2) square-integral form
    t = sp.symbols('t')
    import mpmath as mp
    mp.mp.dps = 40
    res2 = []
    for cvs, kvs in [('3', '0.4'), ('4', '0.75'), ('6', '0.5'),
                     ('10', '0.9'), ('2.5', '0.5')]:
        cv, kv = mp.mpf(cvs), mp.mpf(kvs)
        bb = mp.log(cv*kv)
        integ = 2*kv*mp.quad(lambda tt: mp.sinh(tt/2)**2, [0, bb])
        H2v = -kv*mp.log(kv) - (1-kv)*mp.log(1-kv)
        Av = kv*mp.log(cv) - (1-kv)*mp.log(1-kv) - cv*kv**2/2 + 1/(2*cv)
        res2.append(float(abs(H2v - integ - Av)))
    rep['id2_square_integral'] = max(res2) < 1e-30
    rep['id2_numeric_residuals'] = res2

    # (3) even Taylor coefficients of psi vanish
    ser = sp.series(psi(b), b, 0, 14).removeO()
    pol = sp.Poly(sp.expand(ser), b)
    evens = {j: pol.coeff_monomial(b**j) for j in range(0, 14, 2)}
    rep['psi_even_coeffs'] = {str(j): str(v) for j, v in evens.items()}
    rep['psi_even_zero'] = all(v == 0 for v in evens.values())
    rep['psi_series_odd'] = str(sp.expand(ser))

    # (4) 2-jet matching at kappa0 = 1/c, third derivative gap = -c^2
    A3 = sp.diff(A_closed(k), k, 3)
    H3 = sp.diff(H2(k), k, 3)
    gap0 = sp.simplify((A_closed(k)-H2(k)).subs(k, 1/c))
    gap1 = sp.simplify(sp.diff(A_closed(k)-H2(k), k).subs(k, 1/c))
    gap2 = sp.simplify(sp.diff(A_closed(k)-H2(k), k, 2).subs(k, 1/c))
    gap3 = sp.simplify((A3-H3).subs(k, 1/c))
    rep['jet'] = {'gap0': str(gap0), 'gap1': str(gap1),
                  'gap2': str(gap2), 'gap3': str(gap3),
                  'gap3_equals_minus_c2':
                      sp.simplify(gap3 + c**2) == 0}
    # explicit third-order coefficient: A-H2 ~ -(c^2/6) eps^3
    eps = sp.symbols('eps')
    loc = sp.series((A_closed(k)-H2(k)).subs(k, 1/c+eps), eps, 0, 4).removeO()
    rep['third_order_coeff'] = str(sp.simplify(
        sp.Poly(sp.expand(loc), eps).coeff_monomial(eps**3)))
    rep['third_order_equals_minus_c2_over_6'] = sp.simplify(
        sp.Poly(sp.expand(loc), eps).coeff_monomial(eps**3) + c**2/6) == 0

    # (5) Legendre duals: same value, slope, curvature at beta0=A'(kappa0)
    beta0 = sp.log(c-1)
    rep['dual'] = {}
    for cv in [3, 4, 6, 10]:
        kap = sp.Rational(1, cv)
        A_at = sp.N(A_closed(k).subs({c: cv, k: kap}), 40)
        F_at = sp.N(beta0.subs(c, cv)/cv - A_at, 40)
        slope = sp.N(sp.diff(A_closed(k), k).subs({c: cv, k: kap}), 40)
        curvA = sp.N(sp.diff(A_closed(k), k, 2).subs({c: cv, k: kap}), 40)
        curvH = sp.N(sp.diff(H2(k), k, 2).subs({c: cv, k: kap}), 40)
        rep['dual'][str(cv)] = {
            'slope_eq_beta0': str(sp.N(
                slope - sp.log(cv-1), 30)),
            'curvA': str(curvA), 'curvH': str(curvH),
            'curv_gap': str(sp.N(curvA-curvH, 40)),
            'F_dual': str(F_at)}

    # (6) Gram/curvature identity on the triangle
    w = sp.symbols('w0 w1 w2', positive=True)
    x = sp.symbols('x0 x1 x2', real=True)
    # triangle: all forests = all subsets except the 3-edge set
    Z = (1+w[0])*(1+w[1])*(1+w[2]) - w[0]*w[1]*w[2]
    Zx = sp.expand(Z.subs({w[i]: sp.exp(x[i]) for i in range(3)}))
    logZ = sp.log(Zx)
    Hm = sp.Matrix(3, 3, lambda i, j: sp.diff(logZ, x[i], x[j]))
    sub = {x[i]: sp.log(sp.Rational(1+i, 1)) for i in range(3)}
    wsub = {w[i]: sp.Integer(i+1) for i in range(3)}
    # weighted pair object Q_ef = N_e N_f - N_ef Z
    def N_e(i):
        return sp.expand(w[i]*sp.diff(Z, w[i]))
    def N_ef(i, j):
        return sp.expand(w[i]*w[j]*sp.diff(Z, w[i], w[j]))
    ok_cov = True
    ok_Q = True
    vals = {}
    for i in range(3):
        for j in range(3):
            hij = sp.simplify(Hm[i, j].subs(sub))
            # covariance from the forest measure
            terms = []
            for mask in range(8):
                if mask == 7:
                    continue
                mon = sp.Integer(1)
                for e in range(3):
                    if (mask >> e) & 1:
                        mon *= w[e]
                terms.append((mask, sp.expand(mon)))
            Zv = sum(m for _, m in terms)
            Ee = [sum(m for mask, m in terms if (mask >> e) & 1)/Zv
                  for e in range(3)]
            Eef = sum(m for mask, m in terms
                      if ((mask >> i) & 1) and ((mask >> j) & 1))/Zv
            cov = sp.simplify(Eef - Ee[i]*Ee[j]).subs(wsub)
            Qv = sp.simplify(N_e(i)*N_e(j)-N_ef(i, j)*Z).subs(wsub)
            Zval = Z.subs(wsub)
            if sp.simplify(hij - cov) != 0:
                ok_cov = False
            if i != j and sp.simplify(hij + Qv/Zval**2) != 0:
                ok_Q = False
            vals['%d%d' % (i, j)] = str(sp.N(hij, 20))
    rep['gram'] = {'hess_equals_cov': ok_cov,
                   'hess_equals_minus_Q_over_Z2': ok_Q,
                   'diag_nonneg': all(
                       sp.N(Hm[i, i].subs(sub), 20) >= 0 for i in range(3)),
                   'values': vals}

    rep['all_ok'] = all([rep['id1_A_equals_H2_minus_kpsi'],
                         rep['id2_square_integral'],
                         rep['psi_even_zero'],
                         rep['jet']['gap3_equals_minus_c2'],
                         rep['third_order_equals_minus_c2_over_6'],
                         rep['gram']['hess_equals_cov'],
                         rep['gram']['hess_equals_minus_Q_over_Z2']])
    with open(os.path.join(HERE, 'u_side_identity.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({kk: vv for kk, vv in rep.items()
                      if kk not in ('values',)}, ensure_ascii=False)[:2500])


if __name__ == '__main__':
    main()
