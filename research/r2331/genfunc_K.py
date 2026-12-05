# -*- coding: utf-8 -*-
"""Split B_gen/2 = G^2 + K(z), where G^2 is manifestly coefficientwise
nonnegative.  Test whether K(z) = A*B + A*G + B*G + C*G - C*E - C*D is
coefficientwise nonnegative for every z-monomial.

For a SINGLE factor family we proved the identity
  A*B + A*G + B*G + C*G - C*(E+D) = sum_f (g_f gamma_f - eps_f) P_f^2 >= 0.
If the generating-function version of this identity holds termwise, then
MTP_star follows for ALL alpha and ALL U.
"""
import json
import os
import sympy as sp
from base_edge_verify import t as tv
from genfunc_positivity import build, z

m0, m1, m2 = sp.symbols('m0 m1 m2')


def main():
    rep = {'sympy': sp.__version__}
    cases = [('P1', [(0, 1)], 2), ('P2', [(0, 1), (1, 2)], 3),
             ('P3', [(0, 1), (1, 2), (2, 3)], 4),
             ('P4', [(0, 1), (1, 2), (2, 3), (3, 4)], 5)]
    for name, U, n in cases:
        A, B, G, C, E, Dd = build(U, n)
        K = sp.expand(A*B+A*G+B*G+C*G-C*E-C*Dd)
        py = sp.Poly(K, *(z[:len(U)]))
        bad = 0
        total = 0
        for mon, coeff in py.terms():
            coeff = sp.expand(coeff)
            if coeff == 0:
                continue
            total += 1
            vals = [int(x) for x in sp.Poly(coeff, m0, m1, m2, tv).coeffs()]
            if min(vals) < 0:
                bad += 1
                print(name, mon, 'NEG', min(vals), flush=True)
        rep[name] = {'n_terms': total, 'negative': bad,
                     'all_coeffs_nonnegative': bad == 0}
        print('==', name, total, 'terms,', bad, 'negative', flush=True)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'genfunc_K.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1), flush=True)


if __name__ == '__main__':
    main()
