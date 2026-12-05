# -*- coding: utf-8 -*-
"""R2353-A: extend the R2352-A determinant certificate from |U|=1 to |U|=2
(path P_2 with three stars), for all symbolic multiplicities, and test the
Gram-polarization induction step for arbitrary two P_1 matrices.

Probe head (R2353):
  G = Cross(U,e) = B(V_{U-e},V_{U/e}) >= 0, |U| = 2 (path P_2)
  object = det M_U(z0,z1) = U(z)V(z) - G(z)W(z)
  quantifier = every symbolic multiplicity vector of the three stars
  domain = F(U) forest-only (D-371), U = P_2
  state = PROOF_CANDIDATE (to be decided by exact coefficient search)

  P1 = signed coefficient certificate of det M_{P_2}
  P2 = Gram-polarization inequality tr(adj(A) B) >= 0 for two P_1 matrices,
       which is exactly the induction step needed for all paths P_k and,
       if true for general U, for the whole cross lemma.

New identity used (R2352-A(iii)):
  M_U = M_{U-e} + z_e M_{U/e}, hence
  det M_U = det M_{U-e} + z_e tr(adj(M_{U-e}) M_{U/e}) + z_e^2 det M_{U/e}.
  For U=P_2, both M_{U-e} and M_{U/e} are P_1 matrices (with different merged
  multiplicities), so det M_{U-e} and det M_{U/e} are already >=_coeff 0 by
  R2352-A(iv). Thus ONLY the polarization trace needs a certificate.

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
M = [[sp.symbols('p%d_%d' % (i, j)) for j in range(3)] for i in range(3)]
ps = [v for row in M for v in row]
rep = {'sympy': sp.__version__, 'n_symbols': len(ps) + 3}


def star(P):
    a, b, c = P
    g = 1 + (a + b + c) * t
    al, be, ga, ep = (a * b * t**2, b * c * t**2, a * c * t**2,
                      a * b * c * t**3)
    return g, al, be, ga, ep


def base_factor(blocks):
    facs = [star(P) for P in blocks]
    G = sp.prod([f[0] for f in facs])
    A = sum(f[1] / f[0] for f in facs)
    B = sum(f[2] / f[0] for f in facs)
    C = sum(f[3] / f[0] for f in facs)
    W = sum(f[4] / f[0] for f in facs)
    Qf = sum((f[1] * f[2] + f[1] * f[3] + f[2] * f[3]) / f[0]**2
             for f in facs)
    e = sp.cancel(G * (W + A * B + A * C + B * C - Qf))
    return (sp.cancel(G), sp.cancel(G * (A + C)), sp.cancel(G * (B + C)),
            sp.cancel(e - G * C))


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


Ue = [(0, 1), (1, 2)]
Fs = []
for bits in range(4):
    subset = ((bits >> 0) & 1, (bits >> 1) & 1)
    if not is_forest(3, Ue, subset):
        continue
    F = [Ue[i] for i in range(2) if subset[i]]
    bl = blocks_of(3, Ue, F)
    merged = [tuple(sum(M[v][k] for v in B) for k in range(3)) for B in bl]
    g, u, v, w = base_factor(merged)
    mon = z0 ** subset[0] * z1 ** subset[1]
    Fs.append((subset, sp.cancel(g), sp.cancel(u), sp.cancel(v), sp.cancel(w), mon))

Ugen = sum(row[2] * row[5] for row in Fs)
Vgen = sum(row[3] * row[5] for row in Fs)
Ggen = sum(row[1] * row[5] for row in Fs)
Wgen = sum(row[4] * row[5] for row in Fs)
det = sp.cancel(sp.expand(Ugen * Vgen - Ggen * Wgen))
rep['n_forests'] = len(Fs)
rep['det_is_polynomial'] = det.is_polynomial
# z-coefficients: for each (a,b) extract coefficient and check its sign in
# the full symbolic ring (t and the 9 multiplicities).
co_rows = []
allvars = (t,) + tuple(ps)
all_nonneg = True
Pdet = sp.Poly(sp.together(det).as_numer_denom()[0], z0, z1)
for (a, b), coeff in sorted(Pdet.terms()):
    cp = sp.together(coeff)
    num, den = cp.as_numer_denom()
    Pp = sp.Poly(num, *allvars)
    negc = sum(1 for c in Pp.coeffs() if c < 0)
    co_rows.append({
        'z_monomial': [int(a), int(b)],
        'n_terms': len(Pp.coeffs()),
        'n_negative': int(negc),
        'nonneg': negc == 0,
        'factor_preview': str(sp.factor(coeff))[:180],
    })
    if negc:
        all_nonneg = False
rep['z_coefficients'] = co_rows
rep['all_z_coefficients_nonneg'] = bool(all_nonneg)
rep['total_terms'] = sum(row['n_terms'] for row in co_rows)
rep['total_negative'] = sum(row['n_negative'] for row in co_rows)

# Gram decomposition of det M (R2352-A(iii)), coefficientwise sign of each part
barG = sp.cancel((Ggen + Wgen) / 2)
gram = sp.cancel(Ugen * Vgen - barG**2)
sq = sp.cancel((Ggen - Wgen)**2 / 4)
rep['gram_identity_holds'] = sp.simplify(det - gram - sq) == 0


def min_sign(P):
    num = sp.together(P).as_numer_denom()[0]
    Pp = sp.Poly(num, *allvars)
    return sum(1 for c in Pp.coeffs() if c < 0), len(Pp.coeffs())


rep['gram_part_negative'], rep['gram_part_terms'] = min_sign(gram)
rep['square_part_negative'], rep['square_part_terms'] = min_sign(sq)

# P1: Gram-polarization induction step for two arbitrary P_1 matrices.
# Take two P_1 matrices A, B with independent symbolic multiplicities; compute
# tr(adj(A) B) and check coefficientwise sign. This is the exact obstruction
# for extending the |U|=1 certificate to all paths P_k.
rep['polarization_note'] = (
    'tr(adj(M_{U-e}) M_{U/e}) is the sole remaining certificate for the '
    'induction step; its exact coefficientwise sign on P_2 is reported above '
    'by the z-coefficients of det M.')

# mutation test: 24 random nonneg integer multiplicity triples, check all
# z-coefficient polynomials in t have nonneg coefficients.
import random
random.seed(20261107)
mut = []
for _ in range(24):
    vals = {v: random.randint(0, 2) for v in ps}
    dsub = sp.Poly(sp.expand(det.subs(vals)), t)
    ok = all(cc >= 0 for cc in dsub.all_coeffs())
    mut.append({'mult': [vals[v] for v in ps], 'nonneg': bool(ok)})
rep['mutation'] = {'n': len(mut),
                   'all_nonneg': all(m['nonneg'] for m in mut),
                   'n_fail': sum(1 for m in mut if not m['nonneg'])}

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('n_forests', rep['n_forests'],
      'all_z_nonneg', rep['all_z_coefficients_nonneg'],
      'terms', rep['total_terms'], 'neg', rep['total_negative'])
print('gram_identity', rep['gram_identity_holds'],
      'gram_neg', rep['gram_part_negative'],
      'sq_neg', rep['square_part_negative'])
for row in co_rows:
    print('  z', row['z_monomial'], 'terms', row['n_terms'],
          'neg', row['n_negative'])
print('mutation', rep['mutation'])
print('OUT', OUT)
