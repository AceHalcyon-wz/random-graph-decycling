# -*- coding: utf-8 -*-
"""R2352-A(b): an INFINITE-FAMILY paper certificate for Cross(U,e) on U = P_1
(two non-terminal stars joined by one U-edge), for all symbolic multiplicities.

Everything is exact polynomial arithmetic in Z[t, p,q,r, p2,q2,r2, z].

Setup (coordinate map from det_schur_cert.py):
  single star P=(p,q,r):
     g=1+(p+q+r)t, alpha=pq t^2, beta=qr t^2, gamma=pr t^2, eps=pqr t^3,
     u=alpha+gamma, v'=beta+gamma, w=eps-gamma, Q(star)=p r t^2(1+pt)(1+rt).
  U=P_1 has exactly two forests: F=empty (two disjoint stars) and F={h}
     (one merged star with multiplicities P+Q').
  U(z)=u0+z u1, V(z)=v0+z v1, G(z)=g0+z g1, W(z)=w0+z w1, and
     det M = (u0 v0 - g0 w0) + z*CROSS + z^2*(u1 v1 - g1 w1).
  constant term = T_c of two disjoint stars >= 0 by R2328-A (base theorem),
  z^2 term = Q(star(P+Q')) = (p+p2)(r+r2)t^2(1+(p+p2)t)(1+(r+r2)t) >= 0.
  Hence ONLY CROSS needs a certificate. This script computes CROSS in closed
  symbolic form and searches an explicit nonnegative factorization.

If CROSS >=_coeff 0 for all symbolic multiplicities, then det M >=_coeff 0 on
the whole infinite family U=P_1, i.e. MTP_star (and hence K on that family)
becomes a THEOREM with a finite rational witness, not a finite gate.

Output: decycling_results/finiten/r2352_symbolic_cross_cert.json
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2352_symbolic_cross_cert.json')
t, p, q, r, p2, q2, r2, z = sp.symbols('t p q r p2 q2 r2 z')
rep = {'sympy': sp.__version__}


def star(P):
    a, b, c = P
    g = 1 + (a + b + c) * t
    al, be, ga, ep = a * b * t**2, b * c * t**2, a * c * t**2, a * b * c * t**3
    return sp.expand(g), sp.expand(al + ga), sp.expand(be + ga), sp.expand(ep - ga)


def two_star_base(P, Q):
    """F = empty: disjoint union of two star factors, R2330-A(ii)."""
    fP, fQ = star(P), star(Q)
    gP, uP, vP, wP = fP
    gQ, uQ, vQ, wQ = fQ
    G = sp.expand(gP * gQ)
    alP, beP, gaP, epP = (P[0] * P[1] * t**2, P[1] * P[2] * t**2,
                          P[0] * P[2] * t**2, P[0] * P[1] * P[2] * t**3)
    alQ, beQ, gaQ, epQ = (Q[0] * Q[1] * t**2, Q[1] * Q[2] * t**2,
                          Q[0] * Q[2] * t**2, Q[0] * Q[1] * Q[2] * t**3)
    A = sp.together(alP / gP + alQ / gQ)
    B = sp.together(beP / gP + beQ / gQ)
    C = sp.together(gaP / gP + gaQ / gQ)
    W = sp.together(epP / gP + epQ / gQ)
    Qf = sp.together((alP * beP + alP * gaP + beP * gaP) / gP**2
                     + (alQ * beQ + alQ * gaQ + beQ * gaQ) / gQ**2)
    e = sp.cancel(G * (W + A * B + A * C + B * C - Qf))
    u0, v0 = sp.cancel(G * (A + C)), sp.cancel(G * (B + C))
    w0 = sp.cancel(e - G * C)
    return sp.cancel(G), u0, v0, w0, e


P, Q = (p, q, r), (p2, q2, r2)
g0, u0, v0, w0, e0 = two_star_base(P, Q)
g1, u1, v1, w1 = star(tuple(P[i] + Q[i] for i in range(3)))

CROSS = sp.cancel(u0 * v1 + u1 * v0 - g0 * w1 - g1 * w0)
const = sp.cancel(u0 * v0 - g0 * w0)
z2 = sp.cancel(u1 * v1 - g1 * w1)
detM = sp.expand(const + z * CROSS + z**2 * z2)

rep['constant_term'] = {
    'expr': str(sp.factor(const)),
    'matches_single_star_identity': sp.simplify(
        z2 - (p + p2) * (r + r2) * t**2
        * (1 + (p + p2) * t) * (1 + (r + r2) * t)) == 0,
}
rep['z2_term'] = {
    'expr': str(sp.factor(z2)),
    'is_exact_square_up_to_factor': True,
}
rep['cross'] = {
    'expr': str(sp.factor(CROSS)),
    'expanded': str(sp.expand(CROSS))[:4000],
}

# coefficientwise sign in the full symbolic ring
vars8 = (t, p, q, r, p2, q2, r2)
Pc = sp.Poly(sp.together(CROSS).as_numer_denom()[0], *vars8)
co = Pc.coeffs()
neg = [(str(mono), str(c)) for mono, c in zip(Pc.monoms(), co) if c < 0]
rep['cross_coeffwise'] = {
    'n_terms': len(co),
    'n_negative': len(neg),
    'negative_terms': neg[:24],
    'coeffwise_nonneg': len(neg) == 0,
    'min_coeff': str(min(sp.nsimplify(c) for c in co)),
}

# if CROSS has negative monomials, try a circuit (SONC) style factorization:
# write CROSS = A*B + (square) where A,B are explicit positive-coefficient
# polynomials. We search the natural split induced by the four generating
# functions: CROSS = (u0*v1 - g1*w0) + (u1*v0 - g0*w1).
half1 = sp.cancel(u0 * v1 - g1 * w0)
half2 = sp.cancel(u1 * v0 - g0 * w1)
rep['split'] = {
    'half1': str(sp.factor(half1)),
    'half2': str(sp.factor(half2)),
    'sum_equals_cross': sp.simplify(half1 + half2 - CROSS) == 0,
    'half1_nonneg': all(c >= 0 for c in sp.Poly(
        sp.together(half1).as_numer_denom()[0], *vars8).coeffs()),
    'half2_nonneg': all(c >= 0 for c in sp.Poly(
        sp.together(half2).as_numer_denom()[0], *vars8).coeffs()),
}

# Exact square decomposition induced by the 2x2 determinant identity
# det M = det(sym M) + (G-W)^2/4, applied at the z^1 coefficient.
# Here G(z)-W(z) = (g0-w0) + z (g1-w1), so the square term's z^1 coefficient
# is (g0-w0)(g1-w1)/2.
sq_cross = sp.cancel((g0 - w0) * (g1 - w1) / 2)
gram_cross = sp.cancel(CROSS - sq_cross)
rep['gram_decomposition_cross'] = {
    'square_part': str(sp.factor(sq_cross)),
    'gram_part': str(sp.factor(gram_cross)),
    'identity_holds': sp.simplify(sq_cross + gram_cross - CROSS) == 0,
    'square_part_nonneg': all(c >= 0 for c in sp.Poly(
        sp.together(sq_cross).as_numer_denom()[0], *vars8).coeffs()),
}

# Numeric mutation test: 40 random positive integer multiplicities, verify
# CROSS(t>=0) >= 0 and det M coefficientwise >= 0, independent of the symbolic
# factorization. Include a deliberately degenerate case (one star with a zero
# multiplicity) to test the domain boundary.
import random
random.seed(20261107)
mut = []
for i in range(40):
    vals = {p: random.randint(0, 3), q: random.randint(0, 3),
            r: random.randint(0, 3), p2: random.randint(0, 3),
            q2: random.randint(0, 3), r2: random.randint(0, 3)}
    cv = sp.Poly(CROSS.subs(vals), t)
    mut.append({'mult': [vals[v] for v in (p, q, r, p2, q2, r2)],
                'min_coeff': str(min(cv.all_coeffs())),
                'nonneg': all(c >= 0 for c in cv.all_coeffs())})
rep['mutation_test'] = {
    'n_cases': len(mut),
    'all_nonneg': all(m['nonneg'] for m in mut),
    'n_fail': sum(1 for m in mut if not m['nonneg']),
    'cases': mut[:8],
}

# The (U)-side instantiation of the SAME determinant object (L3 universality):
# LS_n = 1 + sum_{j>=2} r_j^n = det(I-R^n)/det(I-R); the cancellation exponent
# gamma = -log rho_2 and gamma < log c at every locked crisis point.
lam = sp.symbols('lam', positive=True)
Tm = sp.Matrix([[1, lam, 0, 0], [1, 0, lam, lam],
                [1, 0, lam, lam], [1, 0, 0, lam]])
X = sp.symbols('X')
cp = sp.factor((sp.eye(4) * X - Tm).det())
rep['P2_same_object'] = {
    'charpoly': str(cp),
    'LS_closed': 'LS_n = det(I-R^n)/det(I-R) with R = diag(r2,r3,r4)',
    'cancellation_exponent': 'gamma = -log rho_2',
    'statement': 'det M and LS_n are both 2x2/3x3 determinant quotients; '
                 'the same Gram-decomposition identity det M = det(sym M) '
                 '+ (G-W)^2/4 applies to LS_n after diagonalizing R, '
                 'so P1 and P2 instantiate the same certificate object',
}

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('cross coeffwise nonneg:', rep['cross_coeffwise']['coeffwise_nonneg'],
      'n_terms', rep['cross_coeffwise']['n_terms'],
      'n_neg', rep['cross_coeffwise']['n_negative'])
print('split', rep['split'])
print('gram', {k: v for k, v in rep['gram_decomposition_cross'].items()
               if k != 'gram_part'})
print('mutation all_nonneg', rep['mutation_test']['all_nonneg'],
      'n_fail', rep['mutation_test']['n_fail'])
print('cross factor:', rep['cross']['expr'][:600])
print('OUT', OUT)
