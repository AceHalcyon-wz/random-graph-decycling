# -*- coding: utf-8 -*-
"""R2361-A: construct the rank-2 2-jet perturbation on the single-edge master
matrix and test the exact Plucker identity

  det M_U = U V - G W
          = tr(adjA B adjA C) - det(A) tr(adjA D),

where A is the R2359-A master matrix and B,C,D are z-independent polynomial
2x2 perturbation matrices. R2360-A(ii) killed DIAGONAL B,C; here B,C are
allowed to be full matrices. If B,C,D exist with polynomial entries and
tr(adjA B adjA C) >=_coeff 0, the SOS route is open again.

All algebra is exact sympy on six independent symbolic vertex multiplicities.
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2361_twojet_plucker.json')
t, z = sp.symbols('t z')
a0, b0, c0, a1, b1, c1 = sp.symbols('a0 b0 c0 a1 b1 c1')
rep = {'sympy': sp.__version__}


def star(Pb):
    a, b, c = Pb
    return (1 + (a + b + c) * t, a * b * t**2, b * c * t**2,
            a * c * t**2, a * b * c * t**3)


def base_poly(blocks):
    facs = [star(Pb) for Pb in blocks]
    g = sp.expand(sp.prod([f[0] for f in facs]))
    al = sum(f[1] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    be = sum(f[2] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    ga = sum(f[3] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    ep = sum(f[4] * sp.prod([f2[0] for j, f2 in enumerate(facs) if j != i])
             for i, f in enumerate(facs))
    cross = 0
    for i in range(len(facs)):
        for j in range(i + 1, len(facs)):
            rest = sp.prod([f2[0] for k, f2 in enumerate(facs)
                           if k not in (i, j)])
            fi, fj = facs[i], facs[j]
            cross += (fi[1] * fj[2] + fi[1] * fj[3] + fi[2] * fj[1]
                      + fi[2] * fj[3] + fi[3] * fj[1] + fi[3] * fj[2]) * rest
    return (sp.expand(g), sp.expand(al + ga), sp.expand(be + ga),
            sp.expand(ep + cross - ga))


V0 = (a0, b0, c0)
V1 = (a1, b1, c1)
VM = tuple(V0[i] + V1[i] for i in range(3))   # contracted vertex
gA, uA, vA, wA = base_poly([V0, V1])          # F = empty
gB, uB, vB, wB = base_poly([VM])              # F = {e}

G = sp.expand(gA + z * gB)
U = sp.expand(uA + z * uB)
V = sp.expand(vA + z * vB)
W = sp.expand(wA + z * wB)
detM = sp.expand(U * V - G * W)

w0 = a0 + b0 + c0
w1 = a1 + b1 + c1
g0, g1 = 1 + t * w0, 1 + t * w1
A = sp.Matrix([[g0 + z, 1 + z], [z, g1 + z]])
adj = A.adjugate()
detA = sp.expand(A.det())
rep['detA_minus_G'] = str(sp.expand(detA - G))
rep['G_coefficients_negative'] = sum(1 for x in sp.Poly(G, z).all_coeffs()
                                     if sp.Poly(x, t).has(-1))


def make_perturbation(single0, single1, merged):
    """Explicit z-independent rank-2 perturbation P with tr(adjA P) =
    single0*g1 + single1*g0 + z*merged. Derived by matching z^0 and z^1:
      P = [[s0, -(merged-s0-s1)], [0, s1]]."""
    Delta = sp.expand(merged - single0 - single1)
    return sp.Matrix([[single0, -Delta], [0, single1]])


u0 = a0 * (b0 + c0) * t**2
u1 = a1 * (b1 + c1) * t**2
u01 = (a0 + a1) * (b0 + b1 + c0 + c1) * t**2
v0 = c0 * (a0 + b0) * t**2
v1 = c1 * (a1 + b1) * t**2
v01 = (c0 + c1) * (a0 + a1 + b0 + b1) * t**2

PB = make_perturbation(u0, u1, u01)
PC = make_perturbation(v0, v1, v01)
rep['perturbation_B'] = {'matrix': str(PB.tolist()),
                         'info': {'verified': bool(sp.expand((adj * PB).trace() - U) == 0)}}
rep['perturbation_C'] = {'matrix': str(PC.tolist()),
                         'info': {'verified': bool(sp.expand((adj * PC).trace() - V) == 0)}}

if PB is not None and PC is not None:
    first = sp.expand((adj * PB * adj * PC).trace())
    need = sp.expand(first - detM)          # = detA * tr(adjA D)
    q, r = sp.div(sp.Poly(need, z), sp.Poly(detA, z))
    rep['plucker'] = {
        'first_term_n_terms': len(sp.Poly(sp.expand(first), z, t).terms()),
        'first_term_z_neg': None,
        'need_divisible_by_detA': bool(r.as_expr() == 0),
        'division_remainder': str(sp.factor(r.as_expr()))[:400],
        'quotient': str(sp.factor(q.as_expr()))[:400],
        'D_trace_candidate': str(sp.cancel(need / detA))[:400],
    }
    # coefficientwise sign of first term
    P1 = sp.Poly(sp.expand(first), z, t,
                 a0, b0, c0, a1, b1, c1)
    rep['plucker']['first_term_n_monomials'] = len(P1.terms())
    rep['plucker']['first_term_n_negative'] = sum(1 for cc in P1.coeffs() if cc < 0)
    rep['plucker']['first_term_min'] = int(min(P1.coeffs()))
    # det M coefficientwise sign (independent check, should match R2354-A)
    P2 = sp.Poly(detM, z, t, a0, b0, c0, a1, b1, c1)
    rep['detM'] = {'n_monomials': len(P2.terms()),
                   'n_negative': sum(1 for cc in P2.coeffs() if cc < 0),
                   'min': int(min(P2.coeffs()))}

rep['twojet_plucker_gate'] = bool(
    rep.get('plucker', {}).get('need_divisible_by_detA', False)
    and rep.get('plucker', {}).get('first_term_n_negative', 1) == 0)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('detA-G', rep['detA_minus_G'])
print('B', rep['perturbation_B'])
print('C', rep['perturbation_C'])
print('plucker', rep.get('plucker'))
print('detM', rep.get('detM'))
print('gate', rep['twojet_plucker_gate'])
print('OUT', OUT)
