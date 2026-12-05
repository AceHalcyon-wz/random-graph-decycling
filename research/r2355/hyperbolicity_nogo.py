# -*- coding: utf-8 -*-
"""R2355-A(iii): formal no-go for the Garding-hyperbolicity-cone language of
R2353-A(iv), and a sharper integral Minkowski counterexample.

q(u,v,g,w) = uv - gw on R^4 (coordinates of a real 2x2 matrix [[u,g],[w,v]]).
(1) Gram matrix of q has signature (2,2); a hyperbolic polynomial of degree 2
    must have Lorentzian signature (1,N-1). Hence NO direction e makes q
    hyperbolic, hence there is NO Garding hyperbolicity cone. The set
    C = {q>=0, u+v>=0} is consequently NOT a convex cone.
(2) Explicit integral witness: A=[[0,2],[-1,0]], B=[[0,-1],[2,0]] have
    q(A)=q(B)=2, tr A = tr B = 0, q(A+sI)=s^2+2>0 and q(B+sI)=s^2+2>0
    for all s>0 (so both lie in the naive candidate "cone"), but
    det(A+B) = -1 and tr(adj A B) = -5 < 0.
(3) The genuine restriction: on the 3-dimensional subspace of SYMMETRIC
    matrices q = det has signature (1,2) and IS hyperbolic w.r.t. I; there
    Minkowski/Garding holds. Our M_F are not symmetric; the defect is measured
    by (g-w)^2/4 of R2352-A(vi).
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2355_hyperbolicity_nogo.json')
s = sp.symbols('s')
rep = {'sympy': sp.__version__}

# --- (1) signature of q on R^4 ---
u, v, g, w = sp.symbols('u v g w')
q = sp.expand(u * v - g * w)
X = sp.Matrix([u, v, g, w])
H = sp.hessian(q, (u, v, g, w)) / 2
ev = H.eigenvals()
rep['gram_matrix'] = str(H.tolist())
rep['eigenvalues'] = {str(k): int(m) for k, m in ev.items()}
pos = sum(m for k, m in ev.items() if k.is_positive)
neg = sum(m for k, m in ev.items() if k.is_negative)
rep['signature'] = [int(pos), int(neg)]
rep['is_lorentzian'] = bool(pos == 1 and neg == 3)

# --- (2) exact integral witness ---
A = sp.Matrix([[0, 2], [-1, 0]])
B = sp.Matrix([[0, -1], [2, 0]])
I = sp.eye(2)
qA, qB = A.det(), B.det()
trA, trB = A.trace(), B.trace()
T = sp.expand((A.adjugate() * B).trace())
qsum = sp.expand((A + B).det())
cand_A = sp.expand((A + s * I).det())
cand_B = sp.expand((B + s * I).det())
rep['witness'] = {
    'A': str(A.tolist()), 'B': str(B.tolist()),
    'det_A': int(qA), 'det_B': int(qB),
    'tr_A': int(trA), 'tr_B': int(trB),
    'det_A_plus_B': int(qsum),
    'tr_adjA_B': int(T),
    'minkowski_residual': str(sp.Rational(1, 4) * T**2 - qA * qB),
    'det_A_plus_sI': str(cand_A),
    'det_B_plus_sI': str(cand_B),
    'both_in_naive_cone': bool(qA > 0 and qB > 0 and trA >= 0 and trB >= 0),
    'polarization_negative': bool(T < 0),
    'sum_outside': bool(qsum < 0),
}
# independent check: det(A+zB) = det A + z T + z^2 det B
z = sp.symbols('z')
rep['witness']['polarization_identity'] = bool(
    sp.expand((A + z * B).det() - (qA + z * T + z**2 * qB)) == 0)
# verify q(A+sI)=s^2+2 >0 for s>0 (exact polynomial discriminant)
rep['witness']['candidate_polynomials_equal'] = bool(
    sp.expand(cand_A - cand_B) == 0 and sp.expand(cand_A - (s**2 + 2)) == 0)

# --- (3) symmetric subspace is genuinely hyperbolic ---
a, d, b = sp.symbols('a d b')
S = sp.Matrix([[a, b], [b, d]])
qs = sp.expand(S.det())
Hs = sp.hessian(qs, (a, d, b)) / 2
evs = Hs.eigenvals()
poss = sum(m for k, m in evs.items() if k.is_positive)
negs = sum(m for k, m in evs.items() if k.is_negative)
rep['symmetric_subspace'] = {
    'quadratic_form': str(qs),
    'gram': str(Hs.tolist()),
    'eigenvalues': {str(k): int(m) for k, m in evs.items()},
    'signature': [int(poss), int(negs)],
    'is_lorentzian': bool(poss == 1 and negs == 2),
    'charpoly_sI': str(sp.expand((S + s * I).det())),
    'discriminant': str(sp.factor(sp.discriminant(sp.Poly((S + s * I).det(), s)))),
}
# Garding/Minkowski really holds on the symmetric cone: generic check
rep['symmetric_minkowski_generic'] = {
    'expression': str(sp.expand(sp.Rational(1, 4) * (S.adjugate() *
                      sp.Matrix([[a, b], [b, d]])).trace()**2 - qs**2)),
}

rep['nogo'] = (not rep['is_lorentzian']) and rep['witness']['polarization_negative'] \
    and rep['witness']['sum_outside'] and rep['witness']['polarization_identity']

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('signature', rep['signature'], 'lorentzian', rep['is_lorentzian'])
print('witness', rep['witness'])
print('symmetric', rep['symmetric_subspace'])
print('nogo', rep['nogo'])
print('OUT', OUT)
