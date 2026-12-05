# -*- coding: utf-8 -*-
"""THE LAST MILE: re-run the R2331-A(i)-(iii) proof on the EDGE-LEVEL
multivariate ring (one variable per terminal edge).  On this ring
    W_f = eps_f (g_f - 1)  and  g_f gamma_f - eps_f >= 0
are MONOMIAL-WISE identities, so H5
    sum_f eps_f P_f^2 <=_coeff G c
becomes the EXACT IDENTITY
    G c - sum_f eps_f P_f^2 = sum_f (g_f gamma_f - eps_f) P_f^2 >= 0.
Thus C_h = A G^2 + (B-Lambda) G c + Lambda c^2 + (nonneg) closes
term-by-term with NO relaxation, provided the three finite certificates
A >= 0, B - Lambda >= 0, Lambda >= 0 remain coefficientwise nonnegative
when the uniform weight t is refined into per-edge variables.

Combined with
    Q(v0 + w_h v1) = Q(v0) + w_h polar(v0,v1) + w_h^2 Q(v1),
induction over U-edges gives T_c >= 0 on ALL pure star graphs in the
edge-level ring, hence (by specialisation w_e = t) T_c >=_coeff 0,
hence K, hence the (L) half of P1a.
"""
import json
import os
import sympy as sp

G, a, b, c, w, s = sp.symbols('G a b c w s')
mu = sp.symbols('m0 m1 m2')
nu = sp.symbols('n0 n1 n2')
u = sp.symbols('u0 u1 u2')     # edges of star mu to terminals 0,1,2
v = sp.symbols('v0 v1 v2')     # edges of star nu


def star_edge(P, W):
    p0, p1, p2 = P
    w0, w1, w2 = W
    return (1+p0*w0+p1*w1+p2*w2,
            p0*p1*w0*w1, p1*p2*w1*w2, p0*p2*w0*w2,
            p0*p1*p2*w0*w1*w2)


def merged_star(P, Q, U, V):
    """star(mu+nu) on the merged vertex: to terminal i it has mu_i edges of
    type u_i and nu_i edges of type v_i; forests take at most one edge per
    terminal and at most three (one per terminal) for eps."""
    L = [P[i]*U[i]+Q[i]*V[i] for i in range(3)]
    g = 1+L[0]+L[1]+L[2]
    return (sp.expand(g), sp.expand(L[0]*L[1]), sp.expand(L[1]*L[2]),
            sp.expand(L[0]*L[2]), sp.expand(L[0]*L[1]*L[2]))


def add(fam, fac):
    G0, a0, b0, c0, w0, s0 = fam
    g, al, be, ga, ep = fac
    return (sp.expand(G0*g), sp.expand(a0*g+G0*al), sp.expand(b0*g+G0*be),
            sp.expand(c0*g+G0*ga), sp.expand(w0*g+G0*ep),
            sp.expand(g*s0+a0*(be+ga)+b0*(al+ga)+c0*(al+be)))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)


def main():
    F = (G, a, b, c, w, s)
    fmu = star_edge(mu, u)
    fnu = star_edge(nu, v)
    flam = merged_star(mu, nu, u, v)
    f0 = add(add(F, fmu), fnu)
    f1 = add(F, flam)
    X0, Y0, Z0, n0 = XYZ(f0)
    X1, Y1, Z1, n1 = XYZ(f1)
    CH = sp.expand(X0*Y1+X1*Y0-n0*Z1-n1*Z0)
    d = dict(sp.Poly(CH, G, a, b, c, w, s).terms())
    A = sp.expand(d.get((2, 0, 0, 0, 0, 0), 0))
    B = sp.expand(d.get((1, 0, 0, 1, 0, 0), 0))
    L = sp.expand(d.get((0, 1, 1, 0, 0, 0), 0))
    Wc = sp.expand(d.get((1, 0, 0, 0, 1, 0), 0))
    Sc = sp.expand(d.get((1, 0, 0, 0, 0, 1), 0))
    allsyms = list(mu)+list(nu)+list(u)+list(v)+[t_sym]

    def prof(expr):
        if expr == 0:
            return {'zero': True}
        py = sp.Poly(sp.expand(expr), *allsyms)
        vals = [int(x) for x in py.coeffs()]
        return {'n_terms': len(vals), 'min': min(vals),
                'n_neg': sum(1 for x in vals if x < 0)}
    rep = {'sympy': sp.__version__,
           'A': prof(A), 'B': prof(B), 'Lambda': prof(L),
           'B_minus_Lambda': prof(sp.expand(B-L)),
           'shape': {
               'Gw_equals_Gs': sp.expand(Wc-Sc) == 0,
               'Gw_equals_minus_Lambda': sp.expand(Wc+L) == 0,
               'ac_equals_Lambda': sp.expand(d.get((0, 1, 0, 1, 0, 0), 0)-L) == 0,
               'bc_equals_Lambda': sp.expand(d.get((0, 0, 1, 1, 0, 0), 0)-L) == 0,
               'c2_equals_Lambda': sp.expand(d.get((0, 0, 0, 2, 0, 0), 0)-L) == 0,
           },
           'Lambda_factored': str(sp.factor(L))[:300]}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'edge_level_cert.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1)[:2500], flush=True)


t_sym = sp.symbols('t')
if __name__ == '__main__':
    main()
