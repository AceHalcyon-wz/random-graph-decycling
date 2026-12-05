# -*- coding: utf-8 -*-
"""R2331: mixed-term certificate for DISJOINT non-terminal edges h=xy, g=zw
(four non-terminal stars mu,nu,rho,sigma).

D = polar(v(F+mu+nu+rho+sigma), v(F+(mu+nu)+(rho+sigma)))
  + polar(v(F+mu+nu+(rho+sigma)), v(F+(mu+nu)+rho+sigma)).

Also: the parallel-edge case h,g both between x,y is checked by an explicit
forest enumeration in D_hg_brute.py.
"""
import json
import os
import sympy as sp

t = sp.symbols('t')
G, a, b, c, w, s = sp.symbols('G a b c w s')
p = sp.symbols('p0 p1 p2')
q = sp.symbols('q0 q1 q2')
r = sp.symbols('r0 r1 r2')
u = sp.symbols('u0 u1 u2')


def star(P):
    P0, P1, P2 = P
    return (1+(P0+P1+P2)*t, P0*P1*t**2, P1*P2*t**2, P0*P2*t**2,
            P0*P1*P2*t**3)


def add(fam, fac):
    G0, a0, b0, c0, w0, s0 = fam
    g, al, be, ga, ep = fac
    return (sp.expand(G0*g), sp.expand(a0*g+G0*al), sp.expand(b0*g+G0*be),
            sp.expand(c0*g+G0*ga), sp.expand(w0*g+G0*ep),
            sp.expand(g*s0+a0*(be+ga)+b0*(al+ga)+c0*(al+be)))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)


def polar(f0, f1):
    X0, Y0, Z0, n0 = XYZ(f0)
    X1, Y1, Z1, n1 = XYZ(f1)
    return sp.expand(X0*Y1+X1*Y0-n0*Z1-n1*Z0)


def build(facs):
    # start from the ABSTRACT common base factor family F.
    fam = (G, a, b, c, w, s)
    for fac in facs:
        fam = add(fam, fac)
    return fam


def addv(*vs):
    return tuple(sum(v[i] for v in vs) for i in range(3))


mu, nu, ro, si = star(p), star(q), star(r), star(u)
F = (G, a, b, c, w, s)
K1 = build([mu, nu, ro, si])
K2 = build([star(addv(p, q)), star(addv(r, u))])
L1 = build([mu, nu, star(addv(r, u))])
L2 = build([star(addv(p, q)), ro, si])
D = sp.expand(polar(K1, K2)+polar(L1, L2))
D1 = polar(K1, K2)
D2 = polar(L1, L2)

allsyms = list(p)+list(q)+list(r)+list(u)+[G, a, b, c, w, s, t]


def prof(expr):
    py = sp.Poly(expr, *allsyms)
    vals = [int(x) for x in py.coeffs()]
    return {'n_terms': len(vals), 'min': min(vals), 'max': max(vals),
            'n_neg': sum(1 for x in vals if x < 0)}


rep = {'sympy': sp.__version__, 'D_four_aggregate': prof(D),
       'D1_four_aggregate': prof(D1), 'D2_four_aggregate': prof(D2)}
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'D_hg_four.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps(rep, ensure_ascii=False, indent=1))
