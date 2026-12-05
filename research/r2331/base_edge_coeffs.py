# -*- coding: utf-8 -*-
"""R2331: extract the eight aggregate-coefficients of C_h, factor them, and
search for an explicit nonnegativity identity that absorbs the negative part.

C_h is quadratic in the six aggregates (G,a,b,c,w,s).  This script prints:
  - each coefficient polynomial in (p,q,t), factored;
  - the identity  ab+ac+bc-G*s = sum_f (alpha_f beta_f + alpha_f gamma_f
    + beta_f gamma_f) P_f^2  (a coefficientwise nonnegative identity);
  - whether the negative coefficients of G*w and G*s coincide.
"""
import json
import os
import sympy as sp

t = sp.symbols('t')
G, a, b, c, w, s = sp.symbols('G a b c w s')
p = sp.symbols('p0 p1 p2')
q = sp.symbols('q0 q1 q2')


def star(P):
    P0, P1, P2 = P
    return (1 + (P0 + P1 + P2) * t, P0 * P1 * t**2, P1 * P2 * t**2,
            P0 * P2 * t**2, P0 * P1 * P2 * t**3)


def add(fam, fac):
    G0, a0, b0, c0, w0, s0 = fam
    g, al, be, ga, ep = fac
    return (sp.expand(G0*g), sp.expand(a0*g + G0*al), sp.expand(b0*g + G0*be),
            sp.expand(c0*g + G0*ga), sp.expand(w0*g + G0*ep),
            sp.expand(g*s0 + a0*(be+ga) + b0*(al+ga) + c0*(al+be)))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)


mu, nu = star(p), star(q)
lam = star(tuple(p[i]+q[i] for i in range(3)))
f0 = add(add((G, a, b, c, w, s), mu), nu)
f1 = add((G, a, b, c, w, s), lam)
X0, Y0, Z0, n0 = XYZ(f0)
X1, Y1, Z1, n1 = XYZ(f1)
Ch = sp.expand(X0*Y1 + X1*Y0 - n0*Z1 - n1*Z0)
poly = sp.Poly(Ch, G, a, b, c, w, s)

names = {(2,0,0,0,0,0): 'G^2', (1,0,0,1,0,0): 'G*c',
         (1,0,0,0,1,0): 'G*w', (1,0,0,0,0,1): 'G*s',
         (0,1,1,0,0,0): 'a*b', (0,1,0,1,0,0): 'a*c',
         (0,0,1,1,0,0): 'b*c', (0,0,0,2,0,0): 'c^2'}

out = {}
for mon, coeff in poly.terms():
    coeff = sp.expand(coeff)
    if coeff == 0:
        continue
    out[names[mon]] = {
        'expanded': str(coeff),
        'factored': str(sp.factor(coeff)),
        'min_coeff': min(int(v) for v in sp.Poly(coeff, *(list(p)+list(q)+[t])).coeffs()),
        'n_terms': len(sp.Poly(coeff, *(list(p)+list(q)+[t])).terms()),
    }

cw = sp.expand(dict(poly.terms())[(1,0,0,0,1,0)])
cs = sp.expand(dict(poly.terms())[(1,0,0,0,0,1)])
out['G_w_equals_G_s'] = sp.simplify(cw - cs) == 0
out['G_w_plus'] = str(sp.factor(cw))
out['minus_Gw'] = str(sp.factor(-cw))
out['minus_Gs'] = str(sp.factor(-cs))
out['ratio_minusGs_over_abc_coeff'] = None

# coefficient of ab+ac+bc in C_h
cab = sp.expand(dict(poly.terms())[(0,1,1,0,0,0)])
out['coeff_ab_factored'] = str(sp.factor(cab))
out['coeff_minusGs_minus_coeff_ab'] = str(sp.factor(-cs - cab))
out['coeff_minusGw_minus_coeff_ab'] = str(sp.factor(-cw - cab))

fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'base_edge_coeffs.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
for k, v in out.items():
    print(k, '=', v)
