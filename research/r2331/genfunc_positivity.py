# -*- coding: utf-8 -*-
"""Generating-function level test.  Define, for a pure star graph with U-edges,
  Acal(z)=sum_F z^F alpha(F), Bcal, Gcal, Ccal, Ecal, Dcal  (F ranges over all
U-forests, z^F = prod_{e in F} z_e).
Then by bilinearity
  sum_{F uplus G = S} A(F,G) = 2 [z^S] Bcal(z),
  Bcal = Acal*Bcal + Acal*Gcal + Bcal*Gcal + Gcal^2 + Ccal*Gcal
         - Ccal*Ecal - Ccal*Dcal.
If EVERY coefficient of Bcal(z) is coefficientwise nonnegative (in t and the
multiplicities), then MTP_star follows for every alpha and every U by a
positivity-preserving transfer matrix.  This script checks P2 and P3 with
shared symbolic multiplicities.
"""
import json
import os
import sympy as sp
from base_edge_verify import star as star_poly, t as tv
from A_sum_general import fam_data, is_forest

m0, m1, m2 = sp.symbols('m0 m1 m2')
z = sp.symbols('z0 z1 z2 z3')


def all_forests(U, n):
    out = []
    for mask in range(1 << len(U)):
        F = frozenset(i for i in range(len(U)) if (mask >> i) & 1)
        if is_forest(F, U, n):
            out.append(F)
    return out


def zmon(F):
    p = sp.Integer(1)
    for i in F:
        p *= z[i]
    return p


def build(U, n):
    MULTS = [(m0, m1, m2)]*n
    FS = all_forests(U, n)
    gens = [sp.Integer(0)]*6  # alpha,beta,gamma,g,eps,D
    for F in FS:
        d = fam_data(F, U, n, MULTS)
        # aggregate returns (g,al,be,ga,ep,A,B,C,D)
        vals = [d[1], d[2], d[3], d[0], d[4], d[5]]
        for j in range(6):
            gens[j] += zmon(F)*vals[j]
    return [sp.expand(g) for g in gens]


def main():
    rep = {'sympy': sp.__version__}
    cases = [('P1', [(0, 1)], 2), ('P2', [(0, 1), (1, 2)], 3),
             ('P3', [(0, 1), (1, 2), (2, 3)], 4),
             ('P4', [(0, 1), (1, 2), (2, 3), (3, 4)], 5)]
    for name, U, n in cases:
        A, B, G, C, E, Dd = build(U, n)
        Bc = sp.expand(A*B+A*G+B*G+G**2+C*G-C*E-C*Dd)
        py = sp.Poly(Bc, *(z[:len(U)]))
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
                      'genfunc_positivity.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1), flush=True)


if __name__ == '__main__':
    main()
