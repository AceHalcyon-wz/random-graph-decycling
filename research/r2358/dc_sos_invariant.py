# -*- coding: utf-8 -*-
"""R2358-A: sharpen the global SOS remainder to a DELETION-CONTRACTION
invariant, i.e. an object on which the gap becomes an identity candidate.

Recursion (exact, R2353-A(iii) plus the R2356-A(i) square root):
  M_U     = A + z_e B,       A = M_{U-e},  B = M_{U/e}
  X_U     = X_A + z_e X_B,   X_V = sum_{F in F(V)} z^F X_F
  det M_U = det A + z_e T(A,B) + z_e^2 det B
  R_V    := det M_V - X_V^2
  ==> R_U = R_A + z_e S(A,B) + z_e^2 R_B,
      S(A,B) := T(A,B) - 2 X_A X_B.

If R_A, R_B >=_coeff 0 (induction) AND S(A,B) >=_coeff 0, then
R_U >=_coeff 0 and det M_U = X_U^2 + R_U >=_coeff 0 for EVERY U.
This replaces the false pairwise gate (R2357-A: 2448 negative D out of 9087)
by a SINGLE grouped inequality per (U,e), which is a much smaller object.

Two independent engines for the recursion; exact integer and symbolic
shared-multiplicity instances; explicit negative-witness hunt for S.
"""
import io
import json
import os
import random

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2358_dc_sos_invariant.json')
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


def build(Fs, me, drop_edge=None, require=None):
    """Return (G,Ug,Vg,Wg,Xg) with monomials in Z[0..me-1], optionally
    dropping the variable of drop_edge and filtering by membership."""
    G = Ug = Vg = Wg = Xg = sp.Integer(0)
    for row in Fs:
        sub = row[0]
        if require is not None and bool(sub[drop_edge]) != require:
            continue
        mon = sp.Integer(1)
        for i in range(me):
            if sub[i] and i != drop_edge:
                mon *= Z[i]
        G += row[1] * mon
        Ug += row[2] * mon
        Vg += row[3] * mon
        Wg += row[4] * mon
        Xg += row[5] * mon
    return tuple(sp.expand(x) for x in (G, Ug, Vg, Wg, Xg))


def coeff_neg(expr, vars_):
    P0 = sp.Poly(sp.expand(expr), *vars_)
    cs = P0.coeffs()
    return sum(1 for c in cs if c < 0), int(min(cs)) if cs else 0, len(cs)


GRAPHS = [
    ('P3', 4, [(0, 1), (1, 2), (2, 3)]),
    ('K3', 3, [(0, 1), (1, 2), (0, 2)]),
    ('C4', 4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
    ('diamond', 4, [(0, 1), (1, 2), (0, 2), (1, 3), (2, 3)]),
    ('K4', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    ('C5', 5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]),
    ('K23', 5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]),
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
        others = [i for i in range(me)]
        for e in range(me):
            GA, UA, VA, WA, XA = build(Fs, me, e, False)
            GB, UB, VB, WB, XB = build(Fs, me, e, True)
            T = sp.expand(VA * UB + UA * VB - GA * WB - WA * GB)
            S = sp.expand(T - 2 * XA * XB)
            varz = [t] + [Z[i] for i in range(me) if i != e]
            nn, mn, nc = coeff_neg(S, varz)
            # engine 2: full R_U minus R_A - z_e S - z_e^2 R_B == 0
            G, U, V, W, X = build(Fs, me)
            RU = sp.expand(U * V - G * W - X**2)
            RA = sp.expand(UA * VA - GA * WA - XA**2)
            RB = sp.expand(UB * VB - GB * WB - XB**2)
            zfull = sp.expand(RA + Z[e] * S + Z[e]**2 * RB)
            agree = sp.expand(RU - zfull) == 0
            rn, _, _ = coeff_neg(RU, [t] + [Z[i] for i in range(me)])
            if nn and first_neg is None:
                first_neg = {'graph': name, 'seed': seed, 'edge': e,
                             'min_coefficient': mn,
                             'S': str(sp.factor(S))[:500]}
            rows.append({'graph': name, 'seed': seed, 'edge': e,
                         'S_n_negative': nn, 'S_min': mn,
                         'S_n_coefficients': nc,
                         'R_U_n_negative': rn,
                         'recursion_agree': bool(agree)})
            if not agree:
                print('DISAGREE', name, seed, e, flush=True)
        print('DC', name, seed, 'edges', me, 'maxneg',
              max(r['S_n_negative'] for r in rows[-me:]), flush=True)

rep['rows'] = rows
rep['first_negative_S'] = first_neg
rep['n_cases'] = len(rows)
rep['all_S_nonneg'] = all(r['S_n_negative'] == 0 for r in rows)
rep['all_R_nonneg'] = all(r['R_U_n_negative'] == 0 for r in rows)
rep['all_recursion_agree'] = all(r['recursion_agree'] for r in rows)
rep['dc_invariant_gate'] = (rep['all_S_nonneg'] and rep['all_R_nonneg']
                            and rep['all_recursion_agree'])

# --- symbolic shared multiplicities on the small graphs ---
sym_rows = []
for name, nv, Ue in GRAPHS[:4]:
    me = len(Ue)
    mults = [(P, Q, R)] * nv
    Fs = forests(nv, Ue, mults)
    for e in range(me):
        GA, UA, VA, WA, XA = build(Fs, me, e, False)
        GB, UB, VB, WB, XB = build(Fs, me, e, True)
        S = sp.expand(VA * UB + UA * VB - GA * WB - WA * GB - 2 * XA * XB)
        varz = [t, P, Q, R] + [Z[i] for i in range(me) if i != e]
        nn, mn, nc = coeff_neg(S, varz)
        sym_rows.append({'graph': name, 'edge': e, 'n_coefficients': nc,
                         'n_negative': nn, 'min': mn})
        print('SYMDC', name, e, 'coef', nc, 'neg', nn, flush=True)
rep['symbolic_dc'] = sym_rows
rep['all_symbolic_dc_nonneg'] = all(x['n_negative'] == 0 for x in sym_rows)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('cases', rep['n_cases'], 'all_S_nonneg', rep['all_S_nonneg'],
      'all_R_nonneg', rep['all_R_nonneg'], 'agree', rep['all_recursion_agree'])
print('all_symbolic_dc_nonneg', rep['all_symbolic_dc_nonneg'])
print('dc_invariant_gate', rep['dc_invariant_gate'])
print('first_negative_S', first_neg)
print('OUT', OUT)
