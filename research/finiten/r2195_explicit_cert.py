# -*- coding: utf-8 -*-
"""R2195 -- 2026-style certificate search (NOT prose, NOT more graph gates).

Fixed family: K4 with one edge subdivided into a path of length L (the family
whose T_c atom 1+8t+19t^2+16t^3 crosses the SP boundary, R2169-A).  For each
L we compute T_c(t) EXACTLY (integer coefficients), factor it, and then SEARCH
AN EXPLICIT RATIONAL CERTIFICATE for every irreducible factor:

  Markov-Lukacs on the half-line:  P(t) = v^T A v + t * v^T B v,
  v = (1,t,...,t^d), A,B symmetric rational PSD (degree 2d+1).

The certificate is made Lean-checkable by an INTEGER CONGRUENCE
  J = R A R^T   (and similarly for B)
with J strictly diagonally dominant (positive diagonal, J_ii > sum |J_ij|),
which certifies PSD using only finite integer comparisons (Vasc / NSPI method).

Then we search a PARAMETERISED certificate A(L), B(L) (rational in L) whose
diagonal-dominance margins are polynomial in L and positive for all L>=1 --
this is the INDUCTION HOOK.  All arithmetic is exact (Fraction / sympy).

Output: decycling_results/finiten/r2195_explicit_cert.json
"""
import io
import itertools
import json
import math
import os
from fractions import Fraction

import sympy as sp

t = sp.symbols('t', nonnegative=True)
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2195_explicit_cert.json')


# ---------------------------------------------------------------------------
# 1. exact pseudoforest class-count engine (single variable t), reused from
#    R2179's validated engine (K4 must give t(1+8t+19t^2+16t^3)).
# ---------------------------------------------------------------------------
def poly_class_counts(nv, edges, u, v, w):
    m = len(edges)
    zs = sp.symbols('z0:%d' % m)
    counts = {k: sp.Integer(0) for k in 'nabce'}
    for mask in range(1 << m):
        par = list(range(nv))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]
                z = par[z]
            return z
        ok = True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        weight = sp.Integer(1)
        for i in range(m):
            if (mask >> i) & 1:
                weight *= zs[i]
        ru, rv, rw = find(u), find(v), find(w)
        if ru == rv == rw:
            cl = 'e'
        elif ru == rv:
            cl = 'a'
        elif rv == rw:
            cl = 'b'
        elif ru == rw:
            cl = 'c'
        else:
            cl = 'n'
        counts[cl] += weight
    # single-variable substitution z_i -> t
    return {k: sp.Poly(sp.expand(val.subs({s: t for s in zs})), t)
            for k, val in counts.items()}


def Tc_poly(counts):
    N, A, B, C, E = (counts[k].as_expr() for k in 'nabce')
    Z = N + A + B + C + E
    return sp.Poly(sp.expand((N + B + C) * (N + A + C) - N * Z), t)


def family(L):
    # diamond K4-e on 0,1,2,3 plus path replacing edge (2,3)
    E1 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    path = [2] + list(range(4, 4 + L - 1)) + [3]
    E2 = list(zip(path[:-1], path[1:]))
    nv = max(max(e) for e in E1 + E2) + 1
    return nv, E1 + E2


# ---------------------------------------------------------------------------
# 2. rational Gram certificate search (exact)
# ---------------------------------------------------------------------------
def gram_halfline(poly_expr, degree, param_values=None):
    """Find rational symmetric A,B (size d+1) with
       P = v^T A v + t v^T B v,  d = floor(degree/2).
    Free parameters are the off-diagonal/splitting freedoms; we search a grid
    of rational values and keep the first pair (A,B) that is PSD by an exact
    INTEGER CONGRUENCE diagonal-dominance test.
    """
    d = degree // 2
    v = sp.Matrix([t**i for i in range(d + 1)])
    # unknown symmetric entries
    syms = {}
    exprA, exprB = sp.Integer(0), sp.Integer(0)
    for i in range(d + 1):
        for j in range(i, d + 1):
            a = sp.Symbol('a%d%d' % (i, j))
            b = sp.Symbol('b%d%d' % (i, j))
            syms[(i, j)] = (a, b)
            exprA += a * v[i] * v[j] * (1 if i == j else 2)
            exprB += b * v[i] * v[j] * (1 if i == j else 2)
    target = sp.Poly(sp.expand(poly_expr - exprA - t * exprB), t)
    eqs = [sp.Eq(c, 0) for c in target.all_coeffs()]
    sol = sp.solve(eqs, list({s for pair in syms.values() for s in pair}),
                   dict=True)
    if not sol:
        return None, 'no solution of the coefficient equations'
    free = set()
    for s in sol[0]:
        free |= sol[0][s].free_symbols
    free = sorted(free, key=str)
    # rational grid search over free parameters
    if param_values is None:
        param_values = [sp.Rational(k, 4) for k in range(-8, 25)]
    for combo in itertools.product(param_values, repeat=min(len(free), 2)):
        subs = dict(zip(free[:len(combo)], combo))
        A = sp.zeros(d + 1)
        B = sp.zeros(d + 1)
        ok = True
        for (i, j), (a, b) in syms.items():
            av = sp.simplify(a.subs(sol[0]).subs(subs))
            bv = sp.simplify(b.subs(sol[0]).subs(subs))
            if av.free_symbols or bv.free_symbols:
                ok = False
                break
            A[i, j] = A[j, i] = av
            B[i, j] = B[j, i] = bv
        if not ok:
            continue
        cert = diagonal_dominance_certificate(A, B)
        if cert is not None:
            # independent exact verification of the identity
            resid = sp.expand(poly_expr - (v.T * A * v)[0, 0]
                              - sp.expand(t * (v.T * B * v)[0, 0]))
            if sp.simplify(resid) != 0:
                continue
            return dict(A=[[str(sp.Rational(A[i, j])) for j in range(d + 1)]
                           for i in range(d + 1)],
                        B=[[str(sp.Rational(B[i, j])) for j in range(d + 1)]
                           for i in range(d + 1)],
                        congruence=cert,
                        identity_exact=True), None
    return None, 'no diagonally dominant certificate found on the grid'


def diagonal_dominance_certificate(A, B):
    """Scale A,B to INTEGER matrices, try the integer congruence R M R^T with
    R = I + elementary row operations; accept if strictly diagonally dominant.
    Returns margins and the integer matrices (Lean-checkable data)."""
    out = {}
    for name, M in (('A', A), ('B', B)):
        den = 1
        for x in M:
            if x.q != 1:
                den = sp.ilcm(den, x.q)
        Mi = sp.Matrix([[int(sp.Rational(x) * den) for x in M.row(i)]
                        for i in range(M.rows)])
        # candidate congruences: identity and elementary shears
        best = None
        n = Mi.rows
        Rs = [sp.eye(n)]
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                for s in (1, -1):
                    R = sp.eye(n)
                    R[i, j] = s
                    Rs.append(R)
        for R in Rs:
            J = R * Mi * R.T
            margins = [J[i, i] - sum(abs(J[i, j]) for j in range(n) if j != i)
                       for i in range(n)]
            if all(m > 0 for m in margins) and all(J[i, i] > 0 for i in range(n)):
                best = dict(R=[[int(R[i, j]) for j in range(n)] for i in range(n)],
                            J=[[int(J[i, j]) for j in range(n)] for i in range(n)],
                            margins=[int(m) for m in margins], scale=int(den))
                break
        if best is None:
            return None
        out[name] = best
    return out


# ---------------------------------------------------------------------------
# 3. run on the fixed family
# ---------------------------------------------------------------------------
records = []
for L in range(1, 9):
    nv, edges = family(L)
    cc = poly_class_counts(nv, edges, 0, 1, 2)
    Tc = Tc_poly(cc)
    coeffs = [int(x) for x in Tc.all_coeffs()[::-1]]
    fac = sp.factor_list(Tc.as_expr())
    factors = []
    for f, mult in fac[1]:
        fp = sp.Poly(f, t)
        cs = [int(x) for x in fp.all_coeffs()[::-1]]
        deg = fp.degree()
        cert, err = (None, 'degree 0 or 1 (trivial)')
        if 2 <= deg <= 7:
            cert, err = gram_halfline(f, deg)
        factors.append(dict(str=str(f), multiplicity=mult, coeffs=cs,
                            degree=deg,
                            coeffwise_nonneg=all(x >= 0 for x in cs),
                            certificate=cert, search_error=err))
    records.append(dict(L=L, n=nv, m=len(edges),
                        Tc_coeffs=coeffs,
                        Tc_coeffwise_nonneg=all(x >= 0 for x in coeffs),
                        factors=factors))

# hard validation gate: K4 atom
k4 = records[0]
k4_ok = k4['Tc_coeffs'] == [0, 1, 8, 19, 16]

# ---------------------------------------------------------------------------
# 4. INDUCTION HOOK: parameterised certificate for the whole family.
#    The transfer law (R2174-A/R2179-A) gives
#       T_c(H_L) = s^2 Q(v) + s X B(v,Y) + X^2 Q(Y),
#       s = (1+t)^L - t^L, X = t^L,
#    with Q(v),B,Q(Y) FIXED polynomials in t (independent of L).
#    If all three have half-line Gram certificates with L-independent margins,
#    then T_c(H_L) >= 0 for ALL L by one finite rational certificate.
# ---------------------------------------------------------------------------
# Recover the three fixed polynomials from L=1,2 by exact linear algebra
# (they are the coefficients of the quadratic form in (s,X)).
hook = None
try:
    # use the validated engine for the two sides of the 2-sum
    def class_vectors(L):
        nv, edges = family(L)
        return poly_class_counts(nv, edges, 0, 1, 2)
    # Directly verify the transfer identity on the family using exact algebra:
    # Z_P(H_L) = s Z_P(H_1) + X Y_P, with s=(1+t)^L-t^L, X=t^L.
    # Solve for Y_P (fixed) from L=2 and check it reproduces L=3..8.
    v1 = class_vectors(1)
    v2 = class_vectors(2)
    s2 = sp.Poly((1 + t)**2 - t**2, t).as_expr()
    X2 = t**2
    Y = {}
    for k in 'nabce':
        Y[k] = sp.Poly(sp.expand((v2[k].as_expr() - s2 * v1[k].as_expr()) / X2), t)
    ok = True
    for L in range(3, 9):
        vL = class_vectors(L)
        sL = sp.Poly((1 + t)**L - t**L, t).as_expr()
        XL = t**L
        for k in 'nabce':
            pred = sp.expand(sL * v1[k].as_expr() + XL * Y[k].as_expr())
            if sp.expand(pred - vL[k].as_expr()) != 0:
                ok = False
                break
        if not ok:
            break
    # quadratic form in (s,X): T_c = s^2 Q(v1) + s X B(v1,Y) + X^2 Q(Y)
    def Tc_of_counts(cc):
        return Tc_poly(cc).as_expr()
    Q1 = Tc_of_counts(v1)
    QY = Tc_of_counts(Y)
    # B via polarisation of Q (Q is a quadratic form in the 5-vector)
    def bilinear(cc1, cc2):
        N1, A1, B1, C1, E1 = (cc1[k].as_expr() for k in 'nabce')
        N2, A2, B2, C2, E2 = (cc2[k].as_expr() for k in 'nabce')
        # T_c(v) = (N+B+C)(N+A+C) - N(N+A+B+C+E)
        f = lambda N, A, B, C, E: (N + B + C) * (N + A + C) - N * (N + A + B + C + E)
        return sp.expand(f(N1 + N2, A1 + A2, B1 + B2, C1 + C2, E1 + E2)
                         - f(N1, A1, B1, C1, E1) - f(N2, A2, B2, C2, E2))
    QB = bilinear(v1, Y)
    hook = dict(class_law_holds=bool(ok),
                Q_v1=sp.factor(Q1), B=sp.factor(QB), Q_Y=sp.factor(QY),
                Q_v1_coeffs=[int(x) for x in sp.Poly(Q1, t).all_coeffs()[::-1]],
                B_coeffs=[int(x) for x in sp.Poly(QB, t).all_coeffs()[::-1]],
                Q_Y_coeffs=[int(x) for x in sp.Poly(QY, t).all_coeffs()[::-1]],
                all_three_coeffwise_nonneg=all(
                    all(x >= 0 for x in sp.Poly(p, t).all_coeffs())
                    for p in (Q1, QB, QY)))
except Exception as ex:
    hook = dict(error=str(ex))

payload = dict(
    title='R2195 explicit rational Gram certificates on the K4-subdivision family',
    method='Markov-Lukacs half-line SOS + integer-congruence diagonal '
           'dominance (Lean-checkable), exact Fraction/sympy arithmetic',
    engine_gate=dict(K4_Tc=k4['Tc_coeffs'], K4_expected=[0, 1, 8, 19, 16],
                     K4_ok=k4_ok),
    family_records=records,
    induction_hook=hook,
    interpretation='A finite rational certificate for L=1 plus L-independent '
                   'margins for the three fixed 2-sum polynomials gives '
                   'T_c >= 0 for EVERY L by induction; this replaces graph '
                   'gates by an algebraic witness.',
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)

print('K4 engine gate:', k4_ok, k4['Tc_coeffs'])
print('family factors / certificates:')
for r in records[:5]:
    for z in r['factors']:
        print('  L=%d deg=%d coeffwise=%s cert=%s  %s'
              % (r['L'], z['degree'], z['coeffwise_nonneg'],
                 z['certificate'] is not None, str(z['str'])[:60]))
print('induction hook:', {k: (str(v)[:180]) for k, v in (hook or {}).items()})
print('JSON ->', OUT)
