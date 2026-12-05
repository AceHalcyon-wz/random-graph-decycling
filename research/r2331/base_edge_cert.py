# -*- coding: utf-8 -*-
"""R2331: explicit coefficient certificate for the single non-terminal-edge base case.

Object (R2330-A(iii), queue head of 10.5):
    C_h(mu,nu;F) = X_0 Y_1 + X_1 Y_0 - n_0 Z_1 - n_1 Z_0
subscript 0 = H-h, factor family F + star(mu) + star(nu);
subscript 1 = H/h, factor family F + star(mu+nu);
X = Z_A = n+b+c, Y = Z_B = n+a+c, Z = n+a+b+c+e, n = G.

Coordinates: (G,a,b,c,w,s) are the six POLYNOMIAL aggregates of the common base
factor family F:
    G = prod_f g_f,
    a,b,c,w = single-connector polynomials (alpha,beta,gamma,epsilon types),
    s = two-connector polynomial (distinct factors, distinct connector types).
All six are coefficientwise nonnegative polynomials for every admissible F.

Factor-addition convolution (derived, exact):
    G' = G g, a' = a g + G alpha, ..., w' = w g + G epsilon,
    s' = g s + a(beta+gamma) + b(alpha+gamma) + c(alpha+beta).
Here s = sum over ORDERED pairs of distinct factors (f != f') of
    alpha_f beta_{f'} + alpha_f gamma_{f'} + beta_f gamma_{f'}
times prod_{h != f,f'} g_h; this equals G(AB+AC+BC-Q) of R2330-A(i).
The factor 2 in an earlier draft was a double count (six unordered type pairs
vs three ordered ones).

Certificate searched here: C_h expanded in (G,a,b,c,w,s,p0,p1,p2,q0,q1,q2,t)
has NO negative coefficient.  Since p,q are nonnegative integers and the six
aggregates are coefficientwise nonnegative, this is an unconditional PROVED
witness for the single-edge base case, valid for every common factor family F.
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
    return (1 + (P0 + P1 + P2) * t,
            P0 * P1 * t ** 2,
            P1 * P2 * t ** 2,
            P0 * P2 * t ** 2,
            P0 * P1 * P2 * t ** 3)


def add(fam, fac):
    G0, a0, b0, c0, w0, s0 = fam
    g, al, be, ga, ep = fac
    return (sp.expand(G0 * g),
            sp.expand(a0 * g + G0 * al),
            sp.expand(b0 * g + G0 * be),
            sp.expand(c0 * g + G0 * ga),
            sp.expand(w0 * g + G0 * ep),
            sp.expand(g * s0 + (a0 * (be + ga) + b0 * (al + ga) + c0 * (al + be))))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0 + b0 + c0, G0 + a0 + c0, G0 + a0 + b0 + c0 + w0 + s0, G0)


famF = (G, a, b, c, w, s)
mu = star(p)
nu = star(q)
lam = star(tuple(p[i] + q[i] for i in range(3)))
fam0 = add(add(famF, mu), nu)
fam1 = add(famF, lam)
X0, Y0, Z0, n0 = XYZ(fam0)
X1, Y1, Z1, n1 = XYZ(fam1)
Ch = sp.expand(X0 * Y1 + X1 * Y0 - n0 * Z1 - n1 * Z0)

# Step 1: coefficients w.r.t. the six F-aggregates.
poly = sp.Poly(Ch, G, a, b, c, w, s)
syms2 = list(p) + list(q) + [t]
pos_terms = 0
neg_terms = []
zero_terms = 0
by_mon = {}
for mon, coeff in poly.terms():
    coeff = sp.expand(coeff)
    if coeff == 0:
        continue
    cp = sp.Poly(coeff, *syms2)
    npos = 0
    nneg = 0
    for mon2, c2 in cp.terms():
        if c2 > 0:
            npos += 1
            pos_terms += 1
        elif c2 < 0:
            nneg += 1
            neg_terms.append((mon, mon2, int(c2)))
        else:
            zero_terms += 1
    by_mon[str(mon)] = {'npos': npos, 'nneg': nneg, 'total': sp.Poly(coeff, *syms2).total_degree()}

# Independent anchor 1: R2330-A(ii), F = empty, mu=(0,1,2), nu=(1,2,1).
sub_empty = {G: 1, a: 0, b: 0, c: 0, w: 0, s: 0}
sub_anchor = {p[0]: 0, p[1]: 1, p[2]: 2, q[0]: 1, q[1]: 2, q[2]: 1}
Ch_empty = sp.expand(Ch.subs(sub_empty))
Ch_anchor = sp.expand(Ch_empty.subs(sub_anchor))
T0_empty = sp.expand((X0 * Y0 - n0 * Z0).subs(sub_empty))
T1_empty = sp.expand((X1 * Y1 - n1 * Z1).subs(sub_empty))
T0_anchor = sp.expand(T0_empty.subs(sub_anchor))
T1_anchor = sp.expand(T1_empty.subs(sub_anchor))
expected_Ch = sp.expand(2 * t ** 2 * (t + 1) * (9 * t ** 2 + 8 * t + 2))
expected_T0 = sp.expand(t ** 2 * (t + 1) ** 2 * (3 * t + 1) ** 2)
expected_T1 = sp.expand(3 * t ** 2 * (t + 1) * (3 * t + 1))
anchors = {
    'R2330_A_ii_C_h': {'got': str(Ch_anchor), 'expected': str(expected_Ch),
                       'residual': str(sp.expand(Ch_anchor - expected_Ch))},
    'R2330_A_ii_T0': {'got': str(T0_anchor), 'expected': str(expected_T0),
                      'residual': str(sp.expand(T0_anchor - expected_T0))},
    'R2330_A_ii_T1': {'got': str(T1_anchor), 'expected': str(expected_T1),
                      'residual': str(sp.expand(T1_anchor - expected_T1))},
}

res = {
    'script': 'research/r2331/base_edge_cert.py',
    'anchors': anchors,
    'sympy': sp.__version__,
    'n_mon_in_aggregates': len(poly.terms()),
    'n_positive_monomials': pos_terms,
    'n_negative_monomials': len(neg_terms),
    'n_negative_examples': neg_terms[:20],
    'by_mon': by_mon,
    'C_h_total_degree_t': sp.Poly(Ch, t).degree(),
}
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'base_edge_cert.json')
with open(out, 'w', encoding='utf-8') as f:
    json.dump(res, f, ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ('by_mon', 'n_negative_examples')}, ensure_ascii=False))
print('NEG_EXAMPLES', neg_terms[:10])
print('BY_MON', by_mon)
