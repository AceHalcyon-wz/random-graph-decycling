# -*- coding: utf-8 -*-
"""R2358-A(ii): factor the deletion-contraction invariant S(A,B) in the
smallest nontrivial cases, to look for a general closed positive form.

S(A,B) = tr(adj A B) - 2 X_A X_B, with A = M_{U-e}, B = M_{U/e}.
Cases:
  E1   : U = single edge, fully independent symbolic multiplicities (6 syms)
  P2   : U = path on 3 vertices (2 edges), fully symbolic (9 syms) for e=0,1
  K3   : U = triangle, shared symbolic multiplicities, e=0
Outputs the factorization / coefficient sign profile of S.
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2358_s_factor.json')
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


def build(Fs, me, e, require):
    G = U = V = W = X = sp.Integer(0)
    for row in Fs:
        sub = row[0]
        if bool(sub[e]) != require:
            continue
        mon = sp.prod([Z[i] for i in range(me) if sub[i] and i != e])
        G += row[1] * mon
        U += row[2] * mon
        V += row[3] * mon
        W += row[4] * mon
        X += row[5] * mon
    return tuple(sp.expand(x) for x in (G, U, V, W, X))


def analyse(name, nv, Ue, mults, e, syms):
    Fs = forests(nv, Ue, mults)
    GA, UA, VA, WA, XA = build(Fs, len(Ue), e, False)
    GB, UB, VB, WB, XB = build(Fs, len(Ue), e, True)
    T = sp.expand(VA * UB + UA * VB - GA * WB - WA * GB)
    S = sp.expand(T - 2 * XA * XB)
    vars_ = [t] + list(syms) + [Z[i] for i in range(len(Ue)) if i != e]
    P0 = sp.Poly(S, *vars_)
    neg = [(m, c) for m, c in zip(P0.monoms(), P0.coeffs()) if c < 0]
    if len(P0.terms()) <= 2500:
        fac = str(sp.factor(S))[:1200]
        dA = str(sp.factor(UA * VA - GA * WA - XA**2))[:600]
        dB = str(sp.factor(UB * VB - GB * WB - XB**2))[:600]
        Tf = str(sp.factor(T))[:600]
    else:
        fac = dA = dB = Tf = '(factor skipped: too many terms)'
    XAf = str(sp.factor(XA))[:300]
    XBf = str(sp.factor(XB))[:300]
    return {'case': name, 'edge': e, 'n_forests': len(Fs),
            'n_terms': len(P0.terms()), 'n_negative': len(neg),
            'min_coefficient': int(min(P0.coeffs())),
            'S_factored': fac,
            'R_A_factored': dA, 'R_B_factored': dB,
            'T_factored': Tf, 'X_A': XAf, 'X_B': XBf}


rows = []
a1, b1, c1, a2, b2, c2, a3, b3, c3 = sp.symbols('a1 b1 c1 a2 b2 c2 a3 b3 c3')
p, q, r = sp.symbols('p q r')

# E1: single edge, fully symbolic 6 multiplicities
rows.append(analyse('E1_symbolic', 2, [(0, 1)],
                    [(a1, b1, c1), (a2, b2, c2)], 0,
                    (a1, b1, c1, a2, b2, c2)))
# P2: path on 3 vertices. Fully symbolic 9-variable factorisation is too
# expensive; use exact integer multiplicities there, and keep full symbolic
# for the single-edge case (6 symbols) and shared symbolic for K3.
Ue2 = [(0, 1), (1, 2)]
for e in (0, 1):
    rows.append(analyse('P2_integer', 3, Ue2,
                        [(1, 2, 1), (2, 1, 3), (1, 1, 2)], e, ()))
# K3 shared symbolic
Ue3 = [(0, 1), (1, 2), (0, 2)]
for e in (0, 1, 2):
    rows.append(analyse('K3_shared', 3, Ue3,
                        [(p, q, r)] * 3, e, (p, q, r)))
rep['rows'] = rows
rep['all_nonneg'] = all(x['n_negative'] == 0 for x in rows)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
for x in rows:
    print('CASE', x['case'], x['edge'], 'nF', x['n_forests'],
          'terms', x['n_terms'], 'neg', x['n_negative'],
          'min', x['min_coefficient'])
    print('  S =', x['S_factored'][:400])
    print('  RA =', x['R_A_factored'][:220])
    print('  RB =', x['R_B_factored'][:220])
print('all_nonneg', rep['all_nonneg'])
print('OUT', OUT)
