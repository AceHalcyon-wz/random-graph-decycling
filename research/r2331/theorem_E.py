# -*- coding: utf-8 -*-
"""THEOREM E (new, strict): on the EDGE-LEVEL multivariate ring, for any
base factor family,
    T_c = sum_{f != f'} gamma_f gamma_f' P_f P_f'
          + sum_f ( gamma_f^2 + gamma_f g_f - eps_f ) P_f^2 ,
with P_f = G/g_f, G = prod g_f, c = G C = sum_f gamma_f P_f.
Every monomial coefficient is nonnegative: gamma_f g_f - eps_f cancels the
eps_f monomial EXACTLY (eps_f = gamma_f * (m_1 w_1) and g_f - 1 contains the
same monomial m_1 w_1), so no inequality/relaxation is needed.

This is the algebraic form of the unified obstruction: the uniform weight t
had collapsed different edge supports into one degree, creating fake negative
terms; per-edge variables make the cancellation monomial-to-monomial.

Verified symbolically against the direct class formula
    T_c = G^2 (C^2 + C + Q - W)
and against brute-force forest enumeration.
"""
import json
import os
import sympy as sp
from base_edge_verify import star as star_poly

# per-edge variables for one star: w0,w1,w2 (to terminals 0,1,2)
w0, w1, w2 = sp.symbols('w0 w1 w2')


def star_edge(P):
    m0, m1, m2 = P
    w = (w0, w1, w2)
    g = 1 + m0*w0 + m1*w1 + m2*w2
    al = m0*m1*w0*w1
    be = m1*m2*w1*w2
    ga = m0*m2*w0*w2
    ep = m0*m1*m2*w0*w1*w2
    return (sp.expand(g), al, be, ga, ep)


def poly_clean(expr):
    num, den = sp.fraction(sp.cancel(sp.together(expr)))
    assert sp.simplify(den-1) == 0, 'nontrivial denominator remains'
    return sp.expand(num)


def direct_Tc(facs):
    """T_c via R2330-A class formula on the edge-level ring."""
    G, A, B, C, W, Q = (sp.Integer(1),)+(sp.Integer(0),)*5
    for g, al, be, ga, ep in facs:
        A = sp.expand(A+al/g)
        B = sp.expand(B+be/g)
        C = sp.expand(C+ga/g)
        W = sp.expand(W+ep/g)
        Q = sp.expand(Q+(al*be+al*ga+be*ga)/g**2)
        G = sp.expand(G*g)
    return poly_clean(G**2*(C**2+C+Q-W))


def theorem_E_rhs(facs):
    gs = [f[0] for f in facs]
    G = sp.prod(gs)
    P = [sp.expand(G/g) for g in gs]
    ga = [f[3] for f in facs]
    ep = [f[4] for f in facs]
    out = sp.Integer(0)
    for i in range(len(facs)):
        for j in range(len(facs)):
            if i != j:
                out += ga[i]*ga[j]*P[i]*P[j]
    for i in range(len(facs)):
        out += (ga[i]**2+ga[i]*gs[i]-ep[i])*P[i]**2
    return sp.expand(out)


def main():
    rep = {'sympy': sp.__version__}
    syms = [w0, w1, w2]
    for i, P in enumerate([(0, 1, 2), (1, 2, 1), (2, 0, 3), (1, 1, 1),
                           (3, 2, 1)]):
        facs = [star_edge(P)]
        lhs = direct_Tc(facs)
        rhs = theorem_E_rhs(facs)
        rep['star_%d' % i] = {
            'P': P,
            'identity_residual': str(sp.simplify(lhs-rhs)),
            'gamma_g_minus_eps': str(sp.factor(sp.expand(
                facs[0][3]*facs[0][0]-facs[0][4])))[:200],
            'min_coeff': min(int(x) for x in
                             sp.Poly(sp.expand(facs[0][3]*facs[0][0]
                                               - facs[0][4]), *syms).coeffs()),
        }
    # two independent stars
    f1 = star_edge((0, 1, 2))
    f2 = star_edge((1, 2, 1))
    for name, facs in [('two_stars', [f1, f2]),
                       ('three_stars', [f1, f2, star_edge((1, 0, 2))])]:
        lhs = direct_Tc(facs)
        rhs = theorem_E_rhs(facs)
        rep[name] = {'identity_residual': str(sp.simplify(lhs-rhs)),
                     'Tc_min_coeff': min(int(x) for x in
                                        sp.Poly(sp.expand(lhs), *syms).coeffs())}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'theorem_E.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    for k, v in rep.items():
        print(k, '=', str(v)[:260], flush=True)


if __name__ == '__main__':
    main()
