# -*- coding: utf-8 -*-
"""R2353-A (fast): |U|=2 certificate with denominator-free base-factor formulas.

R2330-A(ii)'s e is a polynomial, not a rational function:
  e = sum_f eps_f prod_{h != f} g_h
      + sum_{f<g} (al_f be_g + al_f ga_g + be_f al_g + be_f ga_g
                   + ga_f al_g + ga_f be_g) prod_{h != f,g} g_h.
Likewise alpha = sum_f al_f prod_{h != f} g_h, etc. No cancellation of
denominators is needed, which makes the symbolic computation fast.

Output: decycling_results/finiten/r2353_p2_cert.json
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2353_p2_cert.json')
t = sp.symbols('t')
z0, z1 = sp.symbols('z0 z1')
M = [[sp.symbols('m%d_%d' % (i, j)) for j in range(3)] for i in range(3)]
ps = [v for row in M for v in row]
rep = {'sympy': sp.__version__}


def star(P):
    a, b, c = P
    return (1 + (a + b + c) * t, a * b * t**2, b * c * t**2,
            a * c * t**2, a * b * c * t**3)


def base_poly(blocks):
    """returns (g, u=alpha+gamma, v=beta+gamma, w=e-gamma) as POLYNOMIALS."""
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
            rest = sp.prod([f2[0] for k2, f2 in enumerate(facs)
                           if k2 not in (i, j)])
            fi, fj = facs[i], facs[j]
            cross += (fi[1] * fj[2] + fi[1] * fj[3] + fi[2] * fj[1]
                      + fi[2] * fj[3] + fi[3] * fj[1] + fi[3] * fj[2]) * rest
    e = sp.expand(ep + cross)
    return g, sp.expand(al + ga), sp.expand(be + ga), sp.expand(e - ga)


def blocks_of(nvert, Uedges, F):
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


def is_forest(nvert, Uedges, subset):
    par = list(range(nvert))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(Uedges):
        if subset[i]:
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True


# gate: denominator-free formula equals R2330-A rational formula on 3 cases
def base_rational(blocks):
    facs = [star(P) for P in blocks]
    G = sp.prod([f[0] for f in facs])
    A = sum(f[1] / f[0] for f in facs)
    B = sum(f[2] / f[0] for f in facs)
    C = sum(f[3] / f[0] for f in facs)
    W = sum(f[4] / f[0] for f in facs)
    Qf = sum((f[1] * f[2] + f[1] * f[3] + f[2] * f[3]) / f[0]**2
             for f in facs)
    e = sp.cancel(G * (W + A * B + A * C + B * C - Qf))
    return sp.cancel(G), sp.cancel(G * (A + C)), sp.cancel(G * (B + C)), \
        sp.cancel(e - G * C)


gate = []
for blocks in [[(1, 1, 1)], [(2, 1, 3)],
               [(1, 1, 1), (2, 1, 1)], [(1, 2, 1), (1, 1, 2), (2, 1, 1)]]:
    a = base_poly(blocks)
    b = base_rational(blocks)
    gate.append({'blocks': [list(x) for x in blocks],
                 'residuals': [str(sp.simplify(x - y)) for x, y in zip(a, b)],
                 'match': all(sp.simplify(x - y) == 0 for x, y in zip(a, b))})
rep['formula_gate'] = gate
rep['formula_gate_pass'] = all(g['match'] for g in gate)

Ue = [(0, 1), (1, 2)]
Fs = []
for bits in range(4):
    subset = ((bits >> 0) & 1, (bits >> 1) & 1)
    if not is_forest(3, Ue, subset):
        continue
    F = [Ue[i] for i in range(2) if subset[i]]
    bl = blocks_of(3, Ue, F)
    merged = [tuple(sum(M[v][k] for v in B) for k in range(3)) for B in bl]
    g, u, v, w = base_poly(merged)
    mon = z0 ** subset[0] * z1 ** subset[1]
    Fs.append((subset, g, u, v, w, mon))

Ugen = sp.expand(sum(row[2] * row[5] for row in Fs))
Vgen = sp.expand(sum(row[3] * row[5] for row in Fs))
Ggen = sp.expand(sum(row[1] * row[5] for row in Fs))
Wgen = sp.expand(sum(row[4] * row[5] for row in Fs))
det = sp.expand(Ugen * Vgen - Ggen * Wgen)
Pdet = sp.Poly(det, z0, z1)
rep['n_forests'] = len(Fs)


def coeffwise_nonneg(expr):
    """check all t-monomial coefficients, each expanded in the 9 multiplicities."""
    Pt = sp.Poly(expr, t)
    nterm, nneg = 0, 0
    for ct in Pt.all_coeffs():
        Pm = sp.Poly(sp.expand(ct), *ps)
        nterm += len(Pm.coeffs())
        nneg += sum(1 for c in Pm.coeffs() if c < 0)
    return nterm, nneg


co_rows = []
for (a, b), coeff in sorted(Pdet.terms()):
    nterm, nneg = coeffwise_nonneg(coeff)
    co_rows.append({'z_monomial': [int(a), int(b)], 'n_terms': nterm,
                    'n_negative': nneg, 'nonneg': nneg == 0})
rep['z_coefficients'] = co_rows
rep['all_z_coefficients_nonneg'] = all(row['nonneg'] for row in co_rows)
rep['total_terms'] = sum(row['n_terms'] for row in co_rows)
rep['total_negative'] = sum(row['n_negative'] for row in co_rows)

# Gram identity (no full expansion of gram/sq in 10 variables)
barG = sp.expand((Ggen + Wgen) / 2)
gram = sp.expand(Ugen * Vgen - barG**2)
sq = sp.expand((Ggen - Wgen)**2 / 4)
rep['gram_identity_holds'] = sp.simplify(det - gram - sq) == 0

# independent mutation test: random integer multiplicities, all (z,t) coeffs
import random
random.seed(20261107)
mut = []
for _ in range(30):
    vals = {v: random.randint(0, 2) for v in ps}
    P = sp.Poly(sp.expand(det.subs(vals)), t, z0, z1)
    mut.append({'mult': [vals[v] for v in ps],
                'nonneg': all(c >= 0 for c in P.coeffs())})
rep['mutation'] = {'n': len(mut),
                   'all_nonneg': all(m['nonneg'] for m in mut),
                   'n_fail': sum(1 for m in mut if not m['nonneg'])}

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('formula_gate_pass', rep['formula_gate_pass'])
print('n_forests', rep['n_forests'],
      'all_z_nonneg', rep['all_z_coefficients_nonneg'],
      'total_terms', rep['total_terms'],
      'total_negative', rep['total_negative'])
print('gram_identity', rep['gram_identity_holds'])
for row in co_rows:
    print(' z', row['z_monomial'], 'terms', row['n_terms'],
          'neg', row['n_negative'])
print('mutation', rep['mutation'])
print('OUT', OUT)
