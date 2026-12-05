# -*- coding: utf-8 -*-
"""R2331: is C_h(H) coefficientwise positive on the abstract aggregate cone
when H has THREE non-terminal edges (path 3-4-5-6, h=(3,4), g=(4,5), k=(5,6))?

C_h(H) = sum_{S,S' subset of {g,k}} t^{|S|+|S'|}
         polar(v(F + partition_S), v(F + partition'_S'))
with the two partitions induced by contraction of the chosen edge subset.
A positive answer would extend the D-certificate to one more edge and suggest
a general deletion-contraction certificate for C_h (hence for K).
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


def build(parts):
    fam = (G, a, b, c, w, s)
    for part in parts:
        fam = add(fam, star(part))
    return fam


def addv(*vs):
    return tuple(sum(v[i] for v in vs) for i in range(3))


# H-h partitions (non-terminal edges g=(4,5), k=(5,6) among stars p,q,r,u)
parts0 = {
    0: [p, q, r, u],
    1: [p, addv(q, r), u],
    2: [p, q, addv(r, u)],
    3: [p, addv(q, r, u)],
}
# H/h partitions (star p+q at vertex 3; edges g'=(3,5), k=(5,6))
parts1 = {
    0: [addv(p, q), r, u],
    1: [addv(p, q, r), u],
    2: [addv(p, q), addv(r, u)],
    3: [addv(p, q, r, u)],
}
weights = {0: 0, 1: 1, 2: 1, 3: 2}
fams0 = {k: build(v) for k, v in parts0.items()}
fams1 = {k: build(v) for k, v in parts1.items()}

import sys
Ch = sp.Integer(0)
for k0 in range(4):
    for k1 in range(4):
        Ch += t**(weights[k0]+weights[k1])*polar(fams0[k0], fams1[k1])
        print('pair', k0, k1, flush=True)
Ch = sp.expand(Ch)
print('expanded', flush=True)
# Group by the six aggregate monomials first: avoids a 19-variable Poly.
pqru_t = list(p)+list(q)+list(r)+list(u)+[t]
py6 = sp.Poly(Ch, G, a, b, c, w, s)
vals = []
for mon, coeff in py6.terms():
    coeff = sp.expand(coeff)
    if coeff == 0:
        continue
    vals.extend(int(x) for x in sp.Poly(coeff, *pqru_t).coeffs())
    print('aggregate monomial', mon, 'accumulated', len(vals), flush=True)
rep = {'sympy': sp.__version__,
       'three_edge_C_h_aggregate': {
           'n_terms': len(vals), 'min': min(vals), 'max': max(vals),
           'n_neg': sum(1 for x in vals if x < 0),
           'n_zero': sum(1 for x in vals if x == 0)}}
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  'three_edge_probe.json')
with open(fn, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print(json.dumps(rep, ensure_ascii=False, indent=1))
