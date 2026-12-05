# -*- coding: utf-8 -*-
"""R2361-A(ii): test whether the explicit rank-2 2-jet perturbation recipe
found on the single edge extends to ALL forest U.

Recipe (R2361-A(i)):
  A_U = I + t diag(w_v) + sum_e z_e J^{(e)} + sum_e E_{i->j}   (R2359-A)
  s_v = a_v (b_v + c_v) t^2        [per-vertex U-data]
  r_v = c_v (a_v + b_v) t^2        [per-vertex V-data]
  Delta^s_e = s_{ij} - s_i - s_j,  s_{ij}=(a_i+a_j)(b_i+b_j+c_i+c_j)t^2
  Delta^r_e = r_{ij} - r_i - r_j,  r_{ij}=(c_i+c_j)(a_i+a_j+b_i+b_j)t^2
  B = diag(s_v) - sum_e Delta^s_e E_{i->j},  C = diag(r_v) - sum_e Delta^r_e E_{i->j}.

Gates:
  G1  det(A_U) = G_U
  G2  tr(adjA B) = U_U,  tr(adjA C) = V_U
  G3  first := tr(adjA B adjA C) >=_coeff 0
  G4  det(A_U) divides (first - det M_U), i.e. the D-trace is polynomial
  G5  det M_U >=_coeff 0  (cross-check with R2354/R2356 certificates)

Shared symbolic multiplicities (p,q,r) on E1,P2,P3,K13; independent exact
integer multiplicities on a 5-vertex tree and a 5-vertex star.
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2361_twojet_general.json')
t = sp.symbols('t')
Z = sp.symbols('z0:8')
P, Q, R = sp.symbols('p q r')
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


def comps(nv, F):
    par = list(range(nv))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for (a, b) in F:
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    d = {}
    for v in range(nv):
        d.setdefault(find(v), []).append(v)
    return list(d.values())


def gen_funcs(nv, Ue, mults):
    G = U = V = W = sp.Integer(0)
    for bits in range(1 << len(Ue)):
        sub = [(bits >> i) & 1 for i in range(len(Ue))]
        F = [Ue[i] for i in range(len(Ue)) if sub[i]]
        bl = comps(nv, F)
        merged = [tuple(sum(mults[v][k] for v in B) for k in range(3))
                  for B in bl]
        g, u, v, w = base_poly(merged)
        mon = sp.prod([Z[i] for i in range(len(Ue)) if sub[i]])
        G += g * mon
        U += u * mon
        V += v * mon
        W += w * mon
    return tuple(sp.expand(x) for x in (G, U, V, W))


def master(nv, Ue, mults):
    A = sp.eye(nv) + t * sp.diag(*[sum(mults[v]) for v in range(nv)])
    for idx, (i, j) in enumerate(Ue):
        B = sp.zeros(nv, nv)
        for pi in (i, j):
            for pj in (i, j):
                B[pi, pj] += 1
        A += Z[idx] * B
        A[i, j] += 1
    return A


def perturb(nv, Ue, mults, which):
    M = sp.zeros(nv, nv)
    for v in range(nv):
        a, b, c = mults[v]
        M[v, v] = (a * (b + c) if which == 'U' else c * (a + b)) * t**2
    for (i, j) in Ue:
        ai, bi, ci = mults[i]
        aj, bj, cj = mults[j]
        if which == 'U':
            si = ai * (bi + ci) * t**2
            sj = aj * (bj + cj) * t**2
            sij = (ai + aj) * (bi + bj + ci + cj) * t**2
        else:
            si = ci * (ai + bi) * t**2
            sj = cj * (aj + bj) * t**2
            sij = (ci + cj) * (ai + aj + bi + bj) * t**2
        M[i, j] = -(sij - si - sj)
    return M


def sign_profile(expr, vars_):
    P0 = sp.Poly(sp.expand(expr), *vars_)
    cs = P0.coeffs()
    return {'n_terms': len(P0.terms()),
            'n_negative': sum(1 for c in cs if c < 0),
            'min': int(min(cs)) if cs else 0}


CASES = [
    ('E1_shared', 2, [(0, 1)], [(P, Q, R)] * 2, (P, Q, R)),
    ('P2_shared', 3, [(0, 1), (1, 2)], [(P, Q, R)] * 3, (P, Q, R)),
    ('P3_shared', 4, [(0, 1), (1, 2), (2, 3)], [(P, Q, R)] * 4, (P, Q, R)),
    ('K13_shared', 4, [(0, 1), (0, 2), (0, 3)], [(P, Q, R)] * 4, (P, Q, R)),
    ('T5_int', 5, [(0, 1), (1, 2), (2, 3), (3, 4)],
     [(1, 2, 1), (2, 1, 3), (1, 3, 2), (3, 1, 1), (2, 2, 1)], ()),
    ('S5_int', 5, [(0, 1), (0, 2), (0, 3), (0, 4)],
     [(1, 2, 1), (2, 1, 3), (1, 3, 2), (3, 1, 1), (2, 2, 1)], ()),
]

rows = []
for name, nv, Ue, mults, syms in CASES:
    G, U, V, W = gen_funcs(nv, Ue, mults)
    detM = sp.expand(U * V - G * W)
    A = master(nv, Ue, mults)
    adj = A.adjugate()
    detA = sp.expand(A.det())
    B = perturb(nv, Ue, mults, 'U')
    C = perturb(nv, Ue, mults, 'V')
    eG = sp.expand(detA - G)
    eU = sp.expand((adj * B).trace() - U)
    eV = sp.expand((adj * C).trace() - V)
    first = sp.expand((adj * B * adj * C).trace())
    vars_ = [t] + list(syms) + list(Z[:len(Ue)])
    sfirst = sign_profile(first, vars_)
    sdet = sign_profile(detM, vars_)
    need = sp.expand(first - detM)
    q, r = sp.div(sp.Poly(need, *Z[:len(Ue)]),
                  sp.Poly(detA, *Z[:len(Ue)]))
    rows.append({'case': name, 'n_vertices': nv, 'n_edges': len(Ue),
                 'detA_eq_G': eG == 0,
                 'tr_adjB_eq_U': eU == 0,
                 'tr_adjC_eq_V': eV == 0,
                 'first_nonneg': sfirst['n_negative'] == 0,
                 'first_n_terms': sfirst['n_terms'],
                 'first_n_negative': sfirst['n_negative'],
                 'detM_nonneg': sdet['n_negative'] == 0,
                 'detM_n_terms': sdet['n_terms'],
                 'need_divisible_by_G': bool(r.as_expr() == 0),
                 'remainder_terms': len(sp.Poly(sp.expand(r.as_expr()),
                                                *vars_).terms())})
    print('TWOJET', name, 'G', eG == 0, 'U', eU == 0, 'V', eV == 0,
          'firstneg', sfirst['n_negative'], 'detMneg', sdet['n_negative'],
          'div', rows[-1]['need_divisible_by_G'], flush=True)

rep['rows'] = rows
rep['all_gates_pass'] = all(x['detA_eq_G'] and x['tr_adjB_eq_U']
                            and x['tr_adjC_eq_V'] and x['first_nonneg']
                            and x['detM_nonneg'] and x['need_divisible_by_G']
                            for x in rows)
rep['n_cases'] = len(rows)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('all_gates_pass', rep['all_gates_pass'])
print('OUT', OUT)
