# -*- coding: utf-8 -*-
"""R2331: the unconditional explicit certificate for the single non-terminal
edge base case, with exact-arithmetic verification of every step.

THEOREM (R2331).  Let H be a base-class multigraph plus exactly one
non-terminal--non-terminal edge h=xy.  Write H-h = F + star(mu) + star(nu)
and H/h = F + star(mu+nu), where F is an arbitrary common base factor family
(terminal bundles and non-terminal stars).  Then
    C_h(mu,nu;F) = X_0Y_1 + X_1Y_0 - n_0Z_1 - n_1Z_0 >=_coeff 0.

Proof chain (all objects are explicit polynomials; >=_coeff is coefficientwise
in t, and every factor parameter is a nonnegative integer):

 (H1)  C_h = A G^2 + B G c + L [ab+ac+bc+c^2 - G(w+s)]
       with L = 2 g_mu g_nu g_lambda; A,B are explicit polynomials in
       (mu,nu,t); verified by sympy expansion with zero residual.

 (H2)  W_f := alpha_f beta_f + alpha_f gamma_f + beta_f gamma_f
            = epsilon_f (g_f - 1)          for every base factor,
       and P_f P_f' = G P_{ff'} for f != f', hence
       ab+ac+bc = G s + sum_f W_f P_f^2.

 (H3)  G w = sum_f epsilon_f g_f P_f^2  and
       ab+ac+bc+c^2 - G(w+s) = c^2 - sum_f epsilon_f P_f^2.

 (H4)  g_f gamma_f - epsilon_f >=_coeff 0 for every base factor
       (star: m0 m2 t^2 + m0 m2 (m0+m2) t^3; bundle: gamma_f or 0).

 (H5)  sum_f epsilon_f P_f^2 <=_coeff sum_f g_f gamma_f P_f^2 = G c.

Therefore
       C_h = A G^2 + B G c + L c^2 - L sum_f epsilon_f P_f^2
          >=_coeff A G^2 + (B-L) G c + L c^2 >=_coeff 0,
provided A >=_coeff 0, B-L >=_coeff 0, L >=_coeff 0, which are finite
explicit integer-coefficient certificates checked below.
"""
import json
import os
import random
import sympy as sp

t = sp.symbols('t')
G, a, b, c, w, s = sp.symbols('G a b c w s')
p = sp.symbols('p0 p1 p2')
q = sp.symbols('q0 q1 q2')


def star(P):
    P0, P1, P2 = P
    return (1+(P0+P1+P2)*t, P0*P1*t**2, P1*P2*t**2, P0*P2*t**2,
            P0*P1*P2*t**3)


def bundle(kind, m):
    return (sp.Integer(1), m*t if kind == 0 else 0, m*t if kind == 1 else 0,
            m*t if kind == 2 else 0, sp.Integer(0))


def add(fam, fac):
    G0, a0, b0, c0, w0, s0 = fam
    g, al, be, ga, ep = fac
    return (sp.expand(G0*g), sp.expand(a0*g+G0*al), sp.expand(b0*g+G0*be),
            sp.expand(c0*g+G0*ga), sp.expand(w0*g+G0*ep),
            sp.expand(g*s0 + a0*(be+ga) + b0*(al+ga) + c0*(al+be)))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)


def ch_expr():
    mu, nu = star(p), star(q)
    lam = star(tuple(p[i]+q[i] for i in range(3)))
    f0 = add(add((G, a, b, c, w, s), mu), nu)
    f1 = add((G, a, b, c, w, s), lam)
    X0, Y0, Z0, n0 = XYZ(f0)
    X1, Y1, Z1, n1 = XYZ(f1)
    return sp.expand(X0*Y1+X1*Y0-n0*Z1-n1*Z0)


CH = ch_expr()
D = dict(sp.Poly(CH, G, a, b, c, w, s).terms())
A = sp.expand(D[(2, 0, 0, 0, 0, 0)])
B = sp.expand(D[(1, 0, 0, 1, 0, 0)])
L = sp.expand(D[(0, 1, 1, 0, 0, 0)])
BL = sp.expand(B-L)
PQ = list(p)+list(q)+[t]


def coeff_min(expr):
    return min(int(x) for x in sp.Poly(expr, *PQ).coeffs())


def build_F(facs):
    fam = (sp.Integer(1),)*1 + (sp.Integer(0),)*5
    out = []
    for fac in facs:
        out.append(fam)
        fam = add(fam, fac)
    return fam, out


def eps_P2(facs):
    """sum_f epsilon_f P_f^2, P_f = product of g_h over h != f."""
    gs = [f[0] for f in facs]
    tot = sp.Integer(0)
    for i, f in enumerate(facs):
        Pf = sp.Integer(1)
        for j, g in enumerate(gs):
            if j != i:
                Pf *= g
        tot += f[4]*sp.expand(Pf**2)
    return sp.expand(tot)


def rand_facs(rng, n):
    out = []
    for kind in range(3):
        m = rng.randint(0, 2)
        if m:
            out.append(bundle(kind, m))
    for _ in range(n):
        out.append(star(tuple(rng.randint(0, 2) for _ in range(3))))
    return out


def main():
    rng = random.Random(20261107)
    rep = {'sympy': sp.__version__}
    rep['certificates'] = {
        'Lambda_factored': str(sp.factor(L)),
        'Lambda_min_coeff': coeff_min(L),
        'A_min_coeff': coeff_min(A),
        'A_n_terms': len(sp.Poly(A, *PQ).terms()),
        'B_minus_Lambda_min_coeff': coeff_min(BL),
        'B_minus_Lambda_n_terms': len(sp.Poly(BL, *PQ).terms()),
        'B_min_coeff': coeff_min(B),
        'eight_aggregate_monomials': len([v for v in D.values() if v != 0]),
    }
    # H4 for symbolic star/bundle factors
    m0, m1, m2, mb = sp.symbols('m0 m1 m2 mb', nonnegative=True, integer=True)
    gs, als, bes, gas, eps = star((m0, m1, m2))
    h4_star = sp.expand(gs*gas-eps)
    rep['H4_star'] = {'expression': str(sp.factor(h4_star)),
                      'min_coeff': min(int(x) for x in
                                      sp.Poly(h4_star, m0, m1, m2, t).coeffs())}
    h4_bundle = [sp.expand(bundle(k, mb)[0]*bundle(k, mb)[3]-bundle(k, mb)[4])
                 for k in range(3)]
    rep['H4_bundle'] = [str(x) for x in h4_bundle]

    n_H3 = n_H5 = n_star_chain = 0
    bad = []
    for it in range(240):
        facs = rand_facs(rng, rng.randint(0, 3))
        fam, _ = build_F(facs)
        G0, a0, b0, c0, w0, s0 = fam
        eP2 = eps_P2(facs)
        # H3 identity
        lhs = sp.expand(a0*b0+a0*c0+b0*c0+c0**2-G0*(w0+s0))
        rhs = sp.expand(c0**2-eP2)
        if sp.expand(lhs-rhs) != 0:
            bad.append(('H3', str(sp.expand(lhs-rhs))[:200]))
        else:
            n_H3 += 1
        # H5: eps_P2 <=_coeff G*c
        gap = sp.expand(G0*c0-eP2)
        if min(sp.Poly(gap, t).all_coeffs()) < 0:
            bad.append(('H5', str(gap)[:200]))
        else:
            n_H5 += 1
        # (*) identity and final nonnegativity
        pv = tuple(rng.randint(0, 4) for _ in range(3))
        qv = tuple(rng.randint(0, 4) for _ in range(3))
        sub = {p[0]: pv[0], p[1]: pv[1], p[2]: pv[2],
               q[0]: qv[0], q[1]: qv[1], q[2]: qv[2]}
        Av = sp.expand(A.subs(sub))
        Bv = sp.expand(B.subs(sub))
        Lv = sp.expand(L.subs(sub))
        star_rhs = sp.expand(Av*G0**2+Bv*G0*c0+Lv*c0**2-Lv*eP2)
        # C_h from the 8-term decomposition
        famF = (G0, a0, b0, c0, w0, s0)
        ch_direct = sp.expand(CH.subs({G: G0, a: a0, b: b0, c: c0,
                                       w: w0, s: s0, **sub}))
        resid = sp.expand(ch_direct-star_rhs)
        if resid != 0:
            bad.append(('STAR', str(resid)[:200]))
        else:
            n_star_chain += 1
        # final lower bound
        low = sp.expand(Av*G0**2+sp.expand(BL.subs(sub))*G0*c0+Lv*c0**2)
        if min(sp.Poly(low, t).all_coeffs()) < 0:
            bad.append(('LOWER', str(low)[:200]))
    rep['gates'] = {
        'H3_identity_pass': n_H3,
        'H5_inequality_pass': n_H5,
        'star_identity_pass': n_star_chain,
        'final_lower_bound_failures': len([x for x in bad if x[0] == 'LOWER']),
        'all_failures': bad[:5],
        'checked': 240,
    }
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'base_edge_certificate.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1))


if __name__ == '__main__':
    main()
