# -*- coding: utf-8 -*-
"""Verify the induction structure of Psi(z) = B_gen/2 = G^2 + K(z).
For U=P2 (3 vertices, 2 edges), group the 9 z-coefficients by the exponent of
z_{e2}: exponent 0 = delete e2 (P1 case), exponent 2 = contract e2,
exponent 1 = CROSS TERM.  Factor the cross term and compare with the
single-edge base case A(mu,nu;F) which is PROVED >= 0.
"""
import json
import os
import sympy as sp
from base_edge_verify import t as tv
from genfunc_positivity import build, z

m0, m1, m2 = sp.symbols('m0 m1 m2')
z0, z1 = z[0], z[1]


def Psi(U, n):
    A, B, G, C, E, Dd = build(U, n)
    return sp.expand(A*B+A*G+B*G+G**2+C*G-C*E-C*Dd)


def main():
    rep = {'sympy': sp.__version__}
    P1 = Psi([(0, 1)], 2)
    P2 = Psi([(0, 1), (1, 2)], 3)
    pp1 = sp.Poly(P1, z0)
    pp2 = sp.Poly(P2, z0, z1)
    rep['P1_by_z0'] = {}
    for k in range(3):
        co = sp.expand(pp1.coeff_monomial(z0**k))
        rep['P1_by_z0'][k] = {'n_terms': len(sp.Poly(co, m0, m1, m2, tv).terms()),
                              'min': min(int(x) for x in
                                         sp.Poly(co, m0, m1, m2, tv).coeffs())
                              if co != 0 else 0,
                              'factor': str(sp.factor(co))[:250]}
    rep['P2_by_z1'] = {}
    for j in range(3):
        # coefficient of z1^j, as polynomial in z0
        co = sp.expand(sum(pp2.coeff_monomial(z0**i * z1**j)*z0**i
                           for i in range(3)))
        rep['P2_by_z1'][j] = {'poly_in_z0': str(co)[:200],
                              'factor': str(sp.factor(co))[:400]}
        pco = sp.Poly(co, z0)
        for i in range(3):
            c = sp.expand(pco.coeff_monomial(z0**i))
            if c == 0:
                continue
            vals = [int(x) for x in sp.Poly(c, m0, m1, m2, tv).coeffs()]
            rep['P2_by_z1'][j]['z0_%d' % i] = {
                'n_terms': len(vals), 'min': min(vals),
                'n_neg': sum(1 for x in vals if x < 0)}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'check_induction.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for k, v in rep.items():
        print(k, '=', str(v)[:500], flush=True)


if __name__ == '__main__':
    main()
