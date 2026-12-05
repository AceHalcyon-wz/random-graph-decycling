# -*- coding: utf-8 -*-
"""R2356-A(ii/iii): fibre cancellation of the z-coefficients of det M_U and
symbolic-multiplicity certificates for |U| = 4,5,6.

(A) Pairwise polarization T(F,F') can have a negative t-coefficient
    (R2355-A(ii), K3 seed 0, pair (0,3), -36 t^6). Here we INVENT the object:
    the fibre  Fib(m) = {(F,F') : z^F z^{F'} = z^m}. The z-coefficient
    C_m = [z^m] det M_U is the sum over the whole fibre. We verify by two
    independent engines that C_m >=_coeff 0 and record the exact cancellation
    (sum of negative pair contributions vs positive compensation).

(B) Push the |U|=3 symbolic-multiplicity certificate (R2354-A) to
    |U| = 4,5,6 with shared symbolic multiplicities p,q,r (three symbols),
    and to partial independence (six symbols) on the smaller graphs.
    All z-coefficients must have zero negative monomial coefficients in
    (t, p, q, r) resp. (t, p,q,r,p2,q2,r2).
"""
import io
import json
import os
import random

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2356_fiber_cancellation.json')
t = sp.symbols('t')
Z = sp.symbols('z0:8')
P, Q, R, P2, Q2, R2 = sp.symbols('p q r p2 q2 r2')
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


def components(nv, F):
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
    comps = {}
    for v in range(nv):
        comps.setdefault(find(v), []).append(v)
    return list(comps.values())


def is_forest(nv, Ue, sub):
    par = list(range(nv))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for i, (a, b) in enumerate(Ue):
        if sub[i]:
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True


def forests(nv, Ue, mults):
    out = []
    for bits in range(1 << len(Ue)):
        sub = tuple((bits >> i) & 1 for i in range(len(Ue)))
        if not is_forest(nv, Ue, sub):
            continue
        F = [Ue[i] for i in range(len(Ue)) if sub[i]]
        bl = components(nv, F)
        merged = [tuple(sum(mults[v][k] for v in B) for k in range(3))
                  for B in bl]
        out.append((sub,) + base_poly(merged))
    return out


def zmono(sub, m):
    return sp.prod([Z[i] for i in range(m) if sub[i]])


# ---------------- (A) fibre cancellation on K3, exact integer multiplicities
# reproduce the RNG stream of research/r2355/pair_polarization.py
GRAPHS = [
    ('P3', 4, [(0, 1), (1, 2), (2, 3)]),
    ('K3', 3, [(0, 1), (1, 2), (0, 2)]),
]
random.seed(20261107)
target = None
for name, nv, Ue in GRAPHS:
    for seed in range(3):
        mults = [tuple(random.randint(0, 3) for _ in range(3)) for _ in range(nv)]
        if name == 'K3' and seed == 0:
            target = (nv, Ue, mults)
rep['fibre_target_mults'] = [list(x) for x in target[2]]

nv, Ue, mults = target
m_edges = len(Ue)
Fs = forests(nv, Ue, mults)
# engine 1: direct determinant coefficient
Ug = sp.expand(sum(row[2] * zmono(row[0], m_edges) for row in Fs))
Vg = sp.expand(sum(row[3] * zmono(row[0], m_edges) for row in Fs))
Gg = sp.expand(sum(row[1] * zmono(row[0], m_edges) for row in Fs))
Wg = sp.expand(sum(row[4] * zmono(row[0], m_edges) for row in Fs))
det = sp.expand(Ug * Vg - Gg * Wg)
Pd = sp.Poly(det, *Z[:m_edges])
direct_coeff = {mono: cf for mono, cf in zip(Pd.monoms(), Pd.coeffs())}

# engine 2: ordered-pair fibre sum
fibre = {}
for i, fi in enumerate(Fs):
    for j, fj in enumerate(Fs):
        mono = tuple(fi[0][k] + fj[0][k] for k in range(m_edges))
        term = sp.expand(fi[3] * fj[2] - fi[1] * fj[4])
        fibre.setdefault(mono, []).append((i, j, term))

fibre_rows = []
engine_agrees = True
all_fibre_nonneg = True
for mono in sorted(fibre):
    s = sp.expand(sum(x[2] for x in fibre[mono]))
    d1 = direct_coeff.get(mono, sp.Integer(0))
    if sp.expand(s - d1) != 0:
        engine_agrees = False
    Pt = sp.Poly(s, t)
    negs = [(int(k[0]), int(c)) for k, c in zip(Pt.monoms(), Pt.coeffs()) if c < 0]
    neg_pairs = []
    for (i, j, term) in fibre[mono]:
        Pij = sp.Poly(term, t)
        if any(c < 0 for c in Pij.all_coeffs()):
            neg_pairs.append({'i': i, 'j': j,
                              'min_coefficient': int(min(Pij.all_coeffs())),
                              'n_negative': sum(1 for c in Pij.all_coeffs() if c < 0),
                              'term': str(sp.factor(term))})
    if negs:
        all_fibre_nonneg = False
    fibre_rows.append({'z_monomial': list(mono), 'n_ordered_pairs': len(fibre[mono]),
                       'n_pairs_with_negative': len(neg_pairs),
                       'sum_n_negative': len(negs),
                       'sum_min_coefficient': int(min(Pt.all_coeffs())),
                       'negative_pairs': neg_pairs[:4],
                       'sum_polynomial': str(sp.factor(s))[:400]})
rep['fibre'] = {
    'graph': 'K3', 'n_forests': len(Fs), 'n_z_coefficients': len(fibre_rows),
    'engines_agree': bool(engine_agrees),
    'all_fibre_coeff_nonneg': bool(all_fibre_nonneg),
    'n_fibres_containing_negative_pairs': sum(1 for x in fibre_rows
                                              if x['n_pairs_with_negative']),
    'rows': fibre_rows,
}

# ---------------- (B) symbolic-multiplicity certificates |U| = 4,5,6
CASES = [
    ('P4_shared', 5, [(0, 1), (1, 2), (2, 3), (3, 4)], 'shared'),
    ('C4_shared', 4, [(0, 1), (1, 2), (2, 3), (0, 3)], 'shared'),
    ('K13_shared', 4, [(0, 1), (0, 2), (0, 3)], 'shared'),
    ('C5_shared', 5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)], 'shared'),
    ('paw_shared', 4, [(0, 1), (1, 2), (0, 2), (0, 3)], 'shared'),
    ('K4_shared', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 'shared'),
    ('C4_partial', 4, [(0, 1), (1, 2), (2, 3), (0, 3)], 'partial'),
    ('paw_partial', 4, [(0, 1), (1, 2), (0, 2), (0, 3)], 'partial'),
]
sym_rows = []
for name, nv, Ue, mode in CASES:
    m_edges = len(Ue)
    if mode == 'shared':
        mu = [(P, Q, R)] * nv
        mv = (P, Q, R)
    else:
        mu = [(P, Q, R), (P, Q, R), (P2, Q2, R2), (P2, Q2, R2)][:nv]
        mv = (P, Q, R, P2, Q2, R2)
    Fs = forests(nv, Ue, mu)
    Ug = sp.expand(sum(row[2] * zmono(row[0], m_edges) for row in Fs))
    Vg = sp.expand(sum(row[3] * zmono(row[0], m_edges) for row in Fs))
    Gg = sp.expand(sum(row[1] * zmono(row[0], m_edges) for row in Fs))
    Wg = sp.expand(sum(row[4] * zmono(row[0], m_edges) for row in Fs))
    d = sp.expand(Ug * Vg - Gg * Wg)
    Pd = sp.Poly(d, *Z[:m_edges])
    total_terms, total_neg, first_neg = 0, 0, None
    for mono, cf in zip(Pd.monoms(), Pd.coeffs()):
        Pc = sp.Poly(sp.expand(cf), t, *mv)
        total_terms += len(Pc.coeffs())
        for c in Pc.coeffs():
            if c < 0:
                total_neg += 1
                if first_neg is None:
                    first_neg = {'z': list(mono), 'coefficient': str(c)}
    sym_rows.append({'name': name, 'mode': mode, 'n_vertices': nv,
                     'n_edges': m_edges, 'n_forests': len(Fs),
                     'n_z_coefficients': len(Pd.monoms()),
                     'n_monomials': total_terms, 'n_negative': total_neg,
                     'all_nonneg': total_neg == 0, 'first_negative': first_neg})
    print('SYMCERT', name, 'nF', len(Fs), 'zco', len(Pd.monoms()),
          'terms', total_terms, 'neg', total_neg, flush=True)

rep['symbolic_certificates'] = sym_rows
rep['all_symbolic_nonneg'] = all(x['all_nonneg'] for x in sym_rows)
rep['total_monomials'] = sum(x['n_monomials'] for x in sym_rows)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('fibre engines_agree', rep['fibre']['engines_agree'],
      'all_nonneg', rep['fibre']['all_fibre_coeff_nonneg'],
      'n_fibres_with_negative_pairs',
      rep['fibre']['n_fibres_containing_negative_pairs'])
print('all_symbolic_nonneg', rep['all_symbolic_nonneg'],
      'total_monomials', rep['total_monomials'])
print('OUT', OUT)
