# -*- coding: utf-8 -*-
"""R2359-A: probe for a master determinant representation of G_U, and for a
Plucker/Cauchy-Binet square structure behind S(A,B).

Part 1: test whether G_U = sum_{F in F(U)} z^F prod_{B in comps(F)} (1+t w_B)
is det(A) for an n x n matrix A affine in z_e, t w_v, with ansatz

  A = I + t diag(w) + sum_e z_e J^{(e)} + sum_e E_{i_e -> j_e}
  (variants: J^{(e)} = all-ones 2x2 block or Laplacian 2x2 block;
   both edge orientations; with/without the oriented rank-one term).

Part 2: for the single-edge base case (fully symbolic 6 multiplicities)
compute the pencil discriminant Disc = T^2 - 4 det A det B and factor it;
if Disc is a perfect square or a positive-coefficient polynomial, that is a
Cauchy-Binet/Gram witness for the sign of T - 2 X_A X_B.

All computations are exact sympy; negative results are recorded as no-go.
"""
import io
import json
import os
import itertools

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2359_master_matrix_probe.json')
t = sp.symbols('t')
W = sp.symbols('w0:6')
Zs = sp.symbols('z0:8')
rep = {'sympy': sp.__version__}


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


def G_of_U(nv, Ue):
    G = sp.Integer(0)
    for bits in range(1 << len(Ue)):
        sub = [(bits >> i) & 1 for i in range(len(Ue))]
        if not is_forest(nv, Ue, sub):
            continue
        F = [Ue[i] for i in range(len(Ue)) if sub[i]]
        gf = sp.prod([1 + t * sum(W[v] for v in B) for B in comps(nv, F)])
        mon = sp.prod([Zs[i] for i in range(len(Ue)) if sub[i]])
        G += gf * mon
    return sp.expand(G)


def ansatz(nv, Ue, orient, kind, use_E):
    A = sp.eye(nv) + t * sp.diag(*W[:nv])
    for idx, (i, j) in enumerate(Ue):
        z = Zs[idx]
        if kind == 'ones':
            B = sp.zeros(nv, nv)
            for p in (i, j):
                for q in (i, j):
                    B[p, q] += 1
        else:
            B = sp.zeros(nv, nv)
            B[i, i] += 1
            B[j, j] += 1
            B[i, j] -= 1
            B[j, i] -= 1
        A += z * B
        if use_E:
            a, b = (i, j) if orient[idx] else (j, i)
            A[a, b] += 1
    return A


GRAPHS = [
    ('E1', 2, [(0, 1)]),
    ('P2', 3, [(0, 1), (1, 2)]),
    ('K3', 3, [(0, 1), (1, 2), (0, 2)]),
    ('P3', 4, [(0, 1), (1, 2), (2, 3)]),
]
probe = []
for name, nv, Ue in GRAPHS:
    G = G_of_U(nv, Ue)
    hits = []
    for kind in ('ones', 'lap'):
        for use_E in (True, False):
            for orient in itertools.product((0, 1), repeat=len(Ue)):
                A = ansatz(nv, Ue, orient, kind, use_E)
                d = sp.expand(A.det())
                if sp.expand(d - G) == 0:
                    hits.append({'kind': kind, 'use_E': use_E,
                                 'orientation': list(orient)})
    probe.append({'graph': name, 'n_vertices': nv, 'n_edges': len(Ue),
                  'n_ansatze_tested': 2 * 2 * (2 ** len(Ue)),
                  'n_hits': len(hits), 'hits': hits[:4],
                  'G_n_terms': len(sp.Poly(G, *Zs[:len(Ue)]).terms())})
    print('ANSATZ', name, 'hits', len(hits), hits[:2], flush=True)
rep['ansatz_probe'] = probe
rep['any_master_matrix'] = any(x['n_hits'] > 0 for x in probe)

# ---- Part 2: pencil discriminant in the single-edge base case ----
a1, b1, c1, a2, b2, c2 = sp.symbols('a1 b1 c1 a2 b2 c2')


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


gA, uA, vA, wA = base_poly([(a1, b1, c1), (a2, b2, c2)])
gB, uB, vB, wB = base_poly([(a1 + a2, b1 + b2, c1 + c2)])
XA, _ = xy_parts([(a1, b1, c1), (a2, b2, c2)])
XB, _ = xy_parts([(a1 + a2, b1 + b2, c1 + c2)])
detA = sp.expand(uA * vA - gA * wA)
detB = sp.expand(uB * vB - gB * wB)
T = sp.expand(vA * uB + uA * vB - gA * wB - wA * gB)
Disc = sp.expand(T**2 - 4 * detA * detB)
S = sp.expand(T - 2 * XA * XB)
syms = [t, a1, b1, c1, a2, b2, c2]
PD = sp.Poly(Disc, *syms)
PS = sp.Poly(S, *syms)
sq = sp.sqrt(Disc) if Disc.is_polynomial() else None
rep['pencil'] = {
    'T_n_terms': len(sp.Poly(T, *syms).terms()),
    'detA_n_terms': len(sp.Poly(detA, *syms).terms()),
    'detB_n_terms': len(sp.Poly(detB, *syms).terms()),
    'disc_n_terms': len(PD.terms()),
    'disc_n_negative': sum(1 for c in PD.coeffs() if c < 0),
    'disc_is_square': bool(sp.sqrt(Disc).is_polynomial()) if sq is not None else False,
    'disc_factor_degree': str(sp.factor(Disc))[:500],
    'S_n_terms': len(PS.terms()),
    'S_n_negative': sum(1 for c in PS.coeffs() if c < 0),
    'S_min': int(min(PS.coeffs())),
    'identity_T_minus_2XA': str(sp.factor(T - 2 * XA))[:300],
}
print('PENCIL', rep['pencil'], flush=True)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('any_master_matrix', rep['any_master_matrix'])
print('OUT', OUT)
