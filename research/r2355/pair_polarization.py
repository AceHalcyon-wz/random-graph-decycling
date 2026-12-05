# -*- coding: utf-8 -*-
"""R2355-A(ii): pairwise polarization counterexample hunt and grouped gates.

Question (queue item 2, sharpened): det M_U = sum_F det M_F z^{2F}
  + sum_{F<F'} T(F,F') z^{F+F'}, with T(F,F') = tr(adj M_F M_{F'}).
Gate B of block_det_identity.py gives det M_F >=_coeff 0 for EVERY forest.
If T(F,F') >=_coeff 0 for every pair of forests, then det M_U >=_coeff 0
for ALL U and Cross(U,e) >=_coeff 0 follows coefficientwise.
This script hunts for the smallest negative T (counterexample-hunter discipline)
and simultaneously checks whether the grouped [z_e^1]-coefficients survive.
"""
import io
import json
import os
import random

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2355_pair_polarization.json')
t = sp.symbols('t')
zs = sp.symbols('z0:8')
rep = {'sympy': sp.__version__}


def star(P):
    a, b, c = P
    return (1 + (a + b + c) * t, a * b * t**2, b * c * t**2,
            a * c * t**2, a * b * c * t**3)


def base_poly(blocks):
    facs = [star(P) for P in blocks]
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
    e = sp.expand(ep + cross)
    return (sp.expand(g), sp.expand(al + ga), sp.expand(be + ga),
            sp.expand(e - ga))


def components(nvert, F):
    par = list(range(nvert))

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
    for v in range(nvert):
        comps.setdefault(find(v), []).append(v)
    return list(comps.values())


def is_forest(nvert, Uedges, sub):
    par = list(range(nvert))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for i, (a, b) in enumerate(Uedges):
        if sub[i]:
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True


def all_forests(nvert, Uedges, mults):
    out = []
    for bits in range(1 << len(Uedges)):
        sub = tuple((bits >> i) & 1 for i in range(len(Uedges)))
        if not is_forest(nvert, Uedges, sub):
            continue
        F = [Uedges[i] for i in range(len(Uedges)) if sub[i]]
        bl = components(nvert, F)
        merged = [tuple(sum(mults[v][k] for v in B) for k in range(3))
                  for B in bl]
        g, u, v, w = base_poly(merged)
        out.append((sub, g, u, v, w))
    return out


def mincoef(expr):
    P = sp.Poly(sp.expand(expr), t)
    cs = P.all_coeffs()
    return min(cs), sum(1 for c in cs if c < 0), len(cs)


GRAPHS = [
    ('P3', 4, [(0, 1), (1, 2), (2, 3)]),
    ('K3', 3, [(0, 1), (1, 2), (0, 2)]),
    ('C4', 4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
    ('diamond', 4, [(0, 1), (1, 2), (0, 2), (1, 3), (2, 3)]),
    ('K4', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    ('K23', 5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]),
    ('C5', 5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]),
]

random.seed(20261107)
rows = []
first_negative = None
for name, nvert, Uedges in GRAPHS:
    m = len(Uedges)
    for seed in range(3):
        mults = [tuple(random.randint(0, 3) for _ in range(3))
                 for _ in range(nvert)]
        Fs = all_forests(nvert, Uedges, mults)
        npair, nneg, worst = 0, 0, None
        for i in range(len(Fs)):
            for j in range(i + 1, len(Fs)):
                _, gi, ui, vi, wi = Fs[i]
                _, gj, uj, vj, wj = Fs[j]
                T = sp.expand(vi * uj + ui * vj - gi * wj - wi * gj)
                mn, nn, nc = mincoef(T)
                npair += 1
                if nn:
                    nneg += 1
                    if worst is None or mn < worst[0]:
                        worst = [int(mn), int(nn), i, j]
                    if first_negative is None:
                        first_negative = {'graph': name, 'seed': seed,
                                          'pair': [i, j], 'min_t_coefficient': int(mn),
                                          'n_negative_t_coefficients': int(nn),
                                          'T': str(sp.factor(T))}
        # exact determinant with z variables, coefficientwise in (t,z)
        Ug = sp.expand(sum(row[2] * sp.prod([zs[k] for k in range(m) if row[0][k]])
                           for row in Fs))
        Vg = sp.expand(sum(row[3] * sp.prod([zs[k] for k in range(m) if row[0][k]])
                           for row in Fs))
        Gg = sp.expand(sum(row[1] * sp.prod([zs[k] for k in range(m) if row[0][k]])
                           for row in Fs))
        Wg = sp.expand(sum(row[4] * sp.prod([zs[k] for k in range(m) if row[0][k]])
                           for row in Fs))
        det = sp.expand(Ug * Vg - Gg * Wg)
        Pd = sp.Poly(det, *([t] + list(zs[:m])))
        coefs = Pd.coeffs()
        det_min = min(coefs)
        det_neg = sum(1 for c in coefs if c < 0)
        # [z_e^1] grouped coefficients
        cross_min, cross_neg = None, 0
        for e in range(m):
            for mono, cf in zip(Pd.monoms(), Pd.coeffs()):
                if mono[1 + e] != 1:
                    continue
                Pc = sp.Poly(cf, t)
                mn = min(Pc.all_coeffs()) if Pc.all_coeffs() else 0
                cross_min = mn if cross_min is None else min(cross_min, mn)
                cross_neg += sum(1 for x in Pc.all_coeffs() if x < 0)
        rows.append({'graph': name, 'seed': seed, 'n_forests': len(Fs),
                     'n_pairs': npair, 'n_negative_pairs': nneg,
                     'worst_negative_pair': worst,
                     'n_det_coefficients': len(coefs),
                     'det_min_coefficient': int(det_min),
                     'det_n_negative': det_neg,
                     'cross_min_coefficient': int(cross_min),
                     'cross_n_negative': cross_neg})

rep['rows'] = rows
rep['first_negative_pair'] = first_negative
rep['n_rows'] = len(rows)
rep['n_pairs_total'] = sum(r['n_pairs'] for r in rows)
rep['n_negative_pairs_total'] = sum(r['n_negative_pairs'] for r in rows)
rep['any_negative_pair'] = rep['n_negative_pairs_total'] > 0
rep['all_det_coeff_nonneg'] = all(r['det_n_negative'] == 0 for r in rows)
rep['all_cross_coeff_nonneg'] = all(r['cross_n_negative'] == 0 for r in rows)
rep['pairwise_sufficient_gate'] = (not rep['any_negative_pair'])

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
for r in rows:
    print('ROW', r['graph'], r['seed'], 'nF', r['n_forests'], 'pairs', r['n_pairs'],
          'negpairs', r['n_negative_pairs'], 'worst', r['worst_negative_pair'],
          'detneg', r['det_n_negative'], 'crossneg', r['cross_n_negative'])
print('totals pairs', rep['n_pairs_total'], 'negpairs', rep['n_negative_pairs_total'])
print('all_det_coeff_nonneg', rep['all_det_coeff_nonneg'],
      'all_cross_coeff_nonneg', rep['all_cross_coeff_nonneg'])
print('first_negative_pair', first_negative)
print('OUT', OUT)
