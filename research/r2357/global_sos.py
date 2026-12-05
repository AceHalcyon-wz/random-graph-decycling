# -*- coding: utf-8 -*-
"""R2357-A: search for a GLOBAL SOS certificate for det M_U (all U).

Object invented: X_F = sum_{i in blocks(F)} gamma_i P_i, the polynomial
square root of the forest-level determinant, det M_F = X_F^2 + Y_F with
Y_F = sum_i gamma_i (1+(a_i+c_i)t) P_i^2  (R2356-A(i)).

Define X_U = sum_F z^F X_F. Then EXACTLY

  det M_U = X_U^2 + sum_F z^{2F} Y_F
          + sum_{F<F'} z^{F+F'} [ T(F,F') - 2 X_F X_{F'} ],
  T(F,F') = tr(adj M_F M_{F'}).

If D(F,F') := T(F,F') - 2 X_F X_{F'} >=_coeff 0 for every pair of forests,
then det M_U >=_coeff 0 for EVERY U (a global inner-point SOS theorem,
closing the determinant-coordinate form of Cross(U,e) >= 0).

This script is a counterexample hunter for D, with two independent engines
for the global identity, plus a search for a corrected square root
X_F -> X_F + lambda * W_F (W_F = sum_i gamma_i P_i (1+(a_i+c_i)t), etc.).
"""
import io
import json
import os
import random

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2357_global_sos.json')
t = sp.symbols('t')
Z = sp.symbols('z0:8')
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


def xy_parts(blocks):
    gs = [1 + (a + b + c) * t for (a, b, c) in blocks]
    k = len(blocks)
    Ps = [sp.expand(sp.prod([gs[h] for h in range(k) if h != i]))
          for i in range(k)]
    X = sp.expand(sum((a * c * t**2) * Ps[i]
                      for i, (a, b, c) in enumerate(blocks)))
    Y = sp.expand(sum((a * c * t**2) * (1 + (a + c) * t) * Ps[i]**2
                      for i, (a, b, c) in enumerate(blocks)))
    return X, Y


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
        X, Y = xy_parts(merged)
        out.append((sub,) + base_poly(merged) + (X, Y))
    return out


def zmono(sub, m):
    return sp.prod([Z[i] for i in range(m) if sub[i]])


def negcount(expr):
    P = sp.Poly(sp.expand(expr), t)
    cs = P.all_coeffs()
    return sum(1 for c in cs if c < 0), int(min(cs)) if cs else 0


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
first_neg = None
for name, nv, Ue in GRAPHS:
    me = len(Ue)
    for seed in range(3):
        mults = [tuple(random.randint(0, 3) for _ in range(3))
                 for _ in range(nv)]
        Fs = forests(nv, Ue, mults)
        npair, nneg, worst = 0, 0, None
        for i in range(len(Fs)):
            for j in range(i + 1, len(Fs)):
                vi, gi, wi, Xi = Fs[i][3], Fs[i][1], Fs[i][4], Fs[i][5]
                vj, gj, wj, Xj = Fs[j][3], Fs[j][1], Fs[j][4], Fs[j][5]
                ui, uj = Fs[i][2], Fs[j][2]
                T = sp.expand(vi * uj + ui * vj - gi * wj - wi * gj)
                D = sp.expand(T - 2 * Xi * Xj)
                nn, mn = negcount(D)
                npair += 1
                if nn:
                    nneg += 1
                    if worst is None or mn < worst[0]:
                        worst = [int(mn), int(nn), i, j]
                    if first_neg is None:
                        first_neg = {'graph': name, 'seed': seed, 'pair': [i, j],
                                     'min_coefficient': int(mn),
                                     'D': str(sp.factor(D))[:400]}
        # engine 1: direct det M_U - X_U^2
        XU = sp.expand(sum(row[5] * zmono(row[0], me) for row in Fs))
        Ug = sp.expand(sum(row[2] * zmono(row[0], me) for row in Fs))
        Vg = sp.expand(sum(row[3] * zmono(row[0], me) for row in Fs))
        Gg = sp.expand(sum(row[1] * zmono(row[0], me) for row in Fs))
        Wg = sp.expand(sum(row[4] * zmono(row[0], me) for row in Fs))
        resid = sp.expand(Ug * Vg - Gg * Wg - XU**2)
        Pres = sp.Poly(resid, *([t] + list(Z[:me])))
        res_neg = sum(1 for c in Pres.coeffs() if c < 0)
        # engine 2: pair-sum remainder
        rem = sp.expand(sum(row[6] * zmono(row[0], me)**2 for row in Fs))
        for i in range(len(Fs)):
            for j in range(i + 1, len(Fs)):
                vi, gi, wi, Xi = Fs[i][3], Fs[i][1], Fs[i][4], Fs[i][5]
                vj, gj, wj, Xj = Fs[j][3], Fs[j][1], Fs[j][4], Fs[j][5]
                ui, uj = Fs[i][2], Fs[j][2]
                T = vi * uj + ui * vj - gi * wj - wi * gj
                rem += zmono(Fs[i][0], me) * zmono(Fs[j][0], me) * (T - 2 * Xi * Xj)
        engines_agree = sp.expand(resid - sp.expand(rem)) == 0
        rows.append({'graph': name, 'seed': seed, 'n_forests': len(Fs),
                     'n_pairs': npair, 'n_negative_D': nneg,
                     'worst_D': worst,
                     'remainder_n_negative': res_neg,
                     'engines_agree': bool(engines_agree)})
        print('SOSGATE', name, seed, 'nF', len(Fs), 'pairs', npair,
              'negD', nneg, 'worst', worst, 'remneg', res_neg,
              'agree', engines_agree, flush=True)

rep['rows'] = rows
rep['first_negative_D'] = first_neg
rep['n_pairs_total'] = sum(r['n_pairs'] for r in rows)
rep['n_negative_D_total'] = sum(r['n_negative_D'] for r in rows)
rep['all_remainder_nonneg'] = all(r['remainder_n_negative'] == 0 for r in rows)
rep['all_engines_agree'] = all(r['engines_agree'] for r in rows)
rep['global_sos_gate'] = rep['n_negative_D_total'] == 0
rep['weaker_remainder_gate'] = rep['all_remainder_nonneg'] and rep['all_engines_agree']

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('pairs', rep['n_pairs_total'], 'negD', rep['n_negative_D_total'])
print('global_sos_gate', rep['global_sos_gate'],
      'weaker_remainder_gate', rep['weaker_remainder_gate'])
print('first_negative_D', first_neg)
print('OUT', OUT)
