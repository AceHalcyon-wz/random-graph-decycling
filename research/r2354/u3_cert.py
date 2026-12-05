# -*- coding: utf-8 -*-
"""R2354-A: |U|=3 (path P_3 and triangle K_3) determinant certificate search.

Probe head:
  G = det M_U >=_coeff 0 for |U| = 3 (section 0.0 queue item 1)
  object = the 27 z-coefficients of det M_U = U V - G W
  quantifier = symbolic multiplicities (shared / partially independent / full)
  domain = F(U) forest-only (D-371), U in {P_3, K_3}
  state = PROOF_CANDIDATE

  P1 = signed-coefficient certificate on |U|=3; if a negative coefficient
       appears, record the smallest witness (counterexample-hunter discipline)
  P2 = decide whether the Garding-cone membership can be replaced by an
       explicit coefficientwise condition on U+V

Uses the denominator-free base-factor identity of R2353-A(i).

Output: decycling_results/finiten/r2354_u3_cert.json
"""
import io
import json
import os
import sys

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2354_u3_cert.json')
t = sp.symbols('t')
zs = sp.symbols('z0 z1 z2')
p, q, r = sp.symbols('p q r')
p2, q2, r2 = sp.symbols('p2 q2 r2')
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


def run_case(name, nvert, Uedges, mults, mode):
    mult_vars = tuple(v for row in mults for v in row) if mode == 'full' \
        else (p, q, r, p2, q2, r2)[: (3 if mode == 'shared' else 6)]
    Fs = []
    for bits in range(1 << len(Uedges)):
        subset = tuple((bits >> i) & 1 for i in range(len(Uedges)))
        if not is_forest(nvert, Uedges, subset):
            continue
        F = [Uedges[i] for i in range(len(Uedges)) if subset[i]]
        bl = blocks_of(nvert, Uedges, F)
        merged = [tuple(sum(mults[v][k] for v in B) for k in range(3))
                  for B in bl]
        g, u, v, w = base_poly(merged)
        mon = sp.prod([zs[i] for i in range(len(Uedges)) if subset[i]])
        Fs.append((g, u, v, w, mon))
    Ugen = sp.expand(sum(row[1] * row[4] for row in Fs))
    Vgen = sp.expand(sum(row[2] * row[4] for row in Fs))
    Ggen = sp.expand(sum(row[0] * row[4] for row in Fs))
    Wgen = sp.expand(sum(row[3] * row[4] for row in Fs))
    det = sp.expand(Ugen * Vgen - Ggen * Wgen)
    Pdet = sp.Poly(det, *zs[:len(Uedges)])
    rows = []
    total_terms, total_neg = 0, 0
    first_neg = None
    for zmono, coeff in sorted(Pdet.terms()):
        Pt = sp.Poly(coeff, t)
        nt, nn = 0, 0
        for ct in Pt.all_coeffs():
            Pm = sp.Poly(sp.expand(ct), *mult_vars)
            nt += len(Pm.coeffs())
            for mono, c in zip(Pm.monoms(), Pm.coeffs()):
                if c < 0:
                    nn += 1
                    if first_neg is None:
                        first_neg = {'z': [int(x) for x in zmono],
                                     't_coeff_monom': [int(x) for x in mono],
                                     'coefficient': str(c)}
        rows.append({'z_monomial': [int(x) for x in zmono],
                     'n_terms': nt, 'n_negative': nn, 'nonneg': nn == 0})
        total_terms += nt
        total_neg += nn
    return {
        'name': name, 'U': [list(x) for x in Uedges],
        'mode': mode, 'n_forests': len(Fs),
        'n_z_coefficients': len(rows),
        'total_terms': total_terms, 'total_negative': total_neg,
        'all_nonneg': total_neg == 0,
        'first_negative': first_neg,
        'rows': rows,
    }


cases = []
# shared multiplicities (3 symbolic variables) -- fast discriminative probe
cases.append(run_case('P3_shared', 4, [(0, 1), (1, 2), (2, 3)],
                      [(p, q, r)] * 4, 'shared'))
cases.append(run_case('K3_shared', 3, [(0, 1), (1, 2), (0, 2)],
                      [(p, q, r)] * 3, 'shared'))
# partially independent: two symbolic triples
cases.append(run_case('K3_partial', 3, [(0, 1), (1, 2), (0, 2)],
                      [(p, q, r), (p, q, r), (p2, q2, r2)], 'partial'))

rep['cases'] = [{k: v for k, v in c.items() if k != 'rows'} for c in cases]
rep['rows'] = {c['name']: c['rows'] for c in cases}
rep['all_cases_nonneg'] = all(c['all_nonneg'] for c in cases)

# independent mutation test on the shared cases (numeric integer mults)
import random
random.seed(20261107)
mut_rows = []
for c in cases[:2]:
    Uedges = [tuple(x) for x in c['U']]
    nvert = 4 if c['name'].startswith('P3') else 3
    for _ in range(20):
        vals = {p: random.randint(0, 2), q: random.randint(0, 2),
                r: random.randint(0, 2)}
        mults = [(p, q, r)] * nvert
        # rebuild determinant with numeric multiplicities
        Fs = []
        for bits in range(1 << len(Uedges)):
            subset = tuple((bits >> i) & 1 for i in range(len(Uedges)))
            if not is_forest(nvert, Uedges, subset):
                continue
            F = [Uedges[i] for i in range(len(Uedges)) if subset[i]]
            bl = blocks_of(nvert, Uedges, F)
            merged = [tuple(sum(mults[v][k].subs(vals) for v in B)
                            for k in range(3)) for B in bl]
            g, u, v, w = base_poly(merged)
            mon = sp.prod([zs[i] for i in range(len(Uedges)) if subset[i]])
            Fs.append((g, u, v, w, mon))
        Ug = sp.expand(sum(x[1] * x[4] for x in Fs))
        Vg = sp.expand(sum(x[2] * x[4] for x in Fs))
        Gg = sp.expand(sum(x[0] * x[4] for x in Fs))
        Wg = sp.expand(sum(x[3] * x[4] for x in Fs))
        d = sp.expand(Ug * Vg - Gg * Wg)
        P = sp.Poly(d, t, *zs[:len(Uedges)])
        mut_rows.append({'case': c['name'], 'mult': [vals[x] for x in (p, q, r)],
                         'nonneg': all(cc >= 0 for cc in P.coeffs())})
rep['mutation'] = {'n': len(mut_rows),
                   'all_nonneg': all(x['nonneg'] for x in mut_rows),
                   'n_fail': sum(1 for x in mut_rows if not x['nonneg'])}

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
for c in cases:
    print('CASE', c['name'], 'nF', c['n_forests'], 'zco', c['n_z_coefficients'],
          'terms', c['total_terms'], 'neg', c['total_negative'],
          'all_nonneg', c['all_nonneg'], 'first_neg', c['first_negative'])
print('all_cases_nonneg', rep['all_cases_nonneg'])
print('mutation', rep['mutation'])
print('OUT', OUT)
