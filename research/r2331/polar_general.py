# -*- coding: utf-8 -*-
"""Symbolic proof of the eight-term lemma for ANY two factor-convolution
families.  A factor family maps the abstract aggregate vector z=(G,a,b,c,w,s)
to
    G' = g G
    a' = g a + alpha G,  b' = g b + beta G,  c' = g c + gamma G,
    w' = g w + eps G,
    s' = g s + A a + B b + C c + D G.
The last row has no w term because w never feeds s in the convolution
s' = g_f s + a(beta_f+gamma_f) + b(alpha_f+gamma_f) + c(alpha_f+beta_f).

Claim: polar(v(z),v'(z)) expanded in (G,a,b,c,w,s) has EXACTLY the eight
monomials G^2, Gc, Gw, Gs, ab, ac, bc, c^2, and the coefficients satisfy
    [Gw]=[Gs]=-[ab]=-[ac]=-[bc]=-[c^2] = -L,
i.e. the certificate shape of R2331-A(i)/(iv) is an algebraic identity of
the convolution semigroup, not a numerical coincidence.
"""
import json
import os
import sympy as sp

tG, a, b, c, w, s = sp.symbols('G a b c w s')
S = sp.symbols('g1 g2 al1 al2 be1 be2 ga1 ga2 ep1 ep2 A1 A2 B1 B2 C1 C2 D1 D2')
(g1, g2, al1, al2, be1, be2, ga1, ga2, ep1, ep2,
 A1, A2, B1, B2, C1, C2, D1, D2) = S


def vec(g, al, be, ga, ep, A, B, C, D):
    Gp = g*tG
    ap = g*a+al*tG
    bp = g*b+be*tG
    cp = g*c+ga*tG
    wp = g*w+ep*tG
    sp_ = g*s+A*a+B*b+C*c+D*tG
    return (Gp+bp+cp, Gp+ap+cp, Gp+ap+bp+cp+wp+sp_, Gp)


X1, Y1, Z1, n1 = vec(g1, al1, be1, ga1, ep1, A1, B1, C1, D1)
X2, Y2, Z2, n2 = vec(g2, al2, be2, ga2, ep2, A2, B2, C2, D2)
P = sp.expand(X1*Y2+X2*Y1-n1*Z2-n2*Z1)
py = sp.Poly(P, tG, a, b, c, w, s)
terms = {k: sp.factor(sp.expand(v)) for k, v in py.terms() if sp.expand(v) != 0}
KEYS = [(2, 0, 0, 0, 0, 0), (1, 0, 0, 1, 0, 0),
        (1, 0, 0, 0, 1, 0), (1, 0, 0, 0, 0, 1),
        (0, 1, 1, 0, 0, 0), (0, 1, 0, 1, 0, 0),
        (0, 0, 1, 1, 0, 0), (0, 0, 0, 2, 0, 0)]
extra = [k for k in terms if k not in KEYS]
L = sp.expand(terms.get((0, 1, 1, 0, 0, 0), 0))
checks = {
    'n_nonzero_monomials': len(terms),
    'extra_monomials': extra,
    'Gw_equals_Gs': sp.expand(terms.get((1, 0, 0, 0, 1, 0), 0)
                              - terms.get((1, 0, 0, 0, 0, 1), 0)) == 0,
    'Gw_equals_minus_L': sp.expand(terms.get((1, 0, 0, 0, 1, 0), 0)+L) == 0,
    'ac_equals_L': sp.expand(terms.get((0, 1, 0, 1, 0, 0), 0)-L) == 0,
    'bc_equals_L': sp.expand(terms.get((0, 0, 1, 1, 0, 0), 0)-L) == 0,
    'c2_equals_L': sp.expand(terms.get((0, 0, 0, 2, 0, 0), 0)-L) == 0,
}
print(json.dumps(checks, ensure_ascii=False, indent=1, default=str))
for k, v in terms.items():
    print(k, '=', v)
A = sp.expand(terms.get((2, 0, 0, 0, 0, 0), 0))
B = sp.expand(terms.get((1, 0, 0, 1, 0, 0), 0))
print('A =', sp.factor(A))
print('B =', sp.factor(B))
print('L =', sp.factor(L))
print('B-L =', sp.factor(sp.expand(B-L)))
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  'polar_general.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump({'checks': {k: str(v) for k, v in checks.items()},
               'A': str(A), 'B': str(B), 'L': str(L),
               'B_minus_L': str(sp.expand(B-L))}, f, ensure_ascii=False,
              indent=1)
