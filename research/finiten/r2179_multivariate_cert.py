# -*- coding: utf-8 -*-
"""R2179-C: upgrade the R2174-A 2-sum transfer certificate to MULTIVARIATE MTP
on the infinite family K4-with-one-subdivided-edge (all L >= 1).

H = H1 (diamond K4-e, 5 edges, terminals 0,1,2, interface 2-3) union P_L.
Class law: Z_P(H) = s Z_P(H1) + X Y_P(H1), with
  s = prod_{i=1..L}(1+y_i) - prod_i y_i  (coefficientwise >= 0),
  X = prod_i y_i                          (coefficientwise >= 0),
both in path variables only; Q(v), B(v,Y), Q(Y) in H1 variables only.
Hence T_c(H) = s^2 Q(v) + s X B(v,Y) + X^2 Q(Y) >=_coeff 0
as soon as the THREE fixed H1-certificates are coefficientwise nonnegative.

Output: decycling_results/finiten/r2179_multivariate_cert.json
"""
import io
import json
import os
import itertools

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2179_multivariate_cert.json')

E1 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]      # diamond, missing (2,3)
xs = sp.symbols('x0:5')
ys = sp.symbols('y1:12')


def forests_classes(edges, symbols, u, v, w, interface=None):
    """five class-count polynomials in the edge variables.

    interface=None  -> ordinary Z_P.
    interface=(p,q) -> Y_P: keep forests with p not~ q, then add edge pq
                       for classification only (weight NOT multiplied).
    """
    nv = max(max(e) for e in edges) + 1
    counts = {k: sp.Integer(0) for k in 'nabce'}
    for mask in range(1 << len(edges)):
        par = list(range(nv))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]
                z = par[z]
            return z
        ok = True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        if interface is not None:
            p, q = interface
            if find(p) == find(q):
                continue
            rp, rq = find(p), find(q)
            par[rp] = rq
        weight = sp.Integer(1)
        for i in range(len(edges)):
            if (mask >> i) & 1:
                weight *= symbols[i]
        ru, rv, rw = find(u), find(v), find(w)
        if ru == rv == rw:
            cl = 'e'
        elif ru == rv:
            cl = 'a'
        elif rv == rw:
            cl = 'b'
        elif ru == rw:
            cl = 'c'
        else:
            cl = 'n'
        counts[cl] += weight
    return counts


def Qform(N, A, B, C, E):
    return sp.expand(A * B + A * C + B * C + C**2 + C * N - N * E)


def coeff_stats(expr, gens):
    p = sp.Poly(sp.expand(expr), *gens)
    coeffs = [int(c) for c in p.coeffs()]
    return dict(n_monomials=len(coeffs), min_coeff=min(coeffs),
                max_coeff=max(coeffs), all_nonneg=all(c >= 0 for c in coeffs),
                expr=str(sp.factor(expr)))


v = forests_classes(E1, xs, 0, 1, 2)
Y = forests_classes(E1, xs, 0, 1, 2, interface=(2, 3))
keys = 'nabce'
Qv = Qform(*(v[k] for k in keys))
QY = Qform(*(Y[k] for k in keys))
BvY = sp.expand(Qform(*(v[k] + Y[k] for k in keys)) - Qv - QY)

cert = dict(
    Q_v=coeff_stats(Qv, xs), B_v_Y=coeff_stats(BvY, xs), Q_Y=coeff_stats(QY, xs),
    v_polys={k: str(sp.factor(v[k])) for k in keys},
    Y_polys={k: str(sp.factor(Y[k])) for k in keys},
)

# independent brute-force check of the full multivariate T_c for L=1..4
def brute_Tc(L):
    path = [2] + list(range(4, 4 + L - 1)) + [3]
    edges = E1 + list(zip(path[:-1], path[1:]))
    syms = list(xs[:5]) + list(ys[:L])
    cc = forests_classes(edges, syms, 0, 1, 2)
    N, A, B, C, E = (cc[k] for k in keys)
    Z = N + A + B + C + E
    return sp.expand((N + B + C) * (N + A + C) - N * Z)


rows = []
for L in range(1, 5):
    s = sp.expand(sp.prod(1 + y for y in ys[:L]) - sp.prod(ys[:L]))
    X = sp.prod(ys[:L])
    pred = sp.expand(s**2 * Qv + s * X * BvY + X**2 * QY)
    brute = brute_Tc(L)
    gens = list(xs[:5]) + list(ys[:L])
    pc, bc = sp.Poly(pred, *gens), sp.Poly(brute, *gens)
    ident = (pc.as_dict() == bc.as_dict())
    rows.append(dict(L=L, identity_holds=bool(ident),
                     n_monomials=len(bc.coeffs()),
                     min_coeff_brute=int(min(bc.coeffs())),
                     all_coeffs_nonneg=all(int(c) >= 0 for c in bc.coeffs()),
                     s_all_nonneg=all(int(c) >= 0 for c in sp.Poly(s, *gens).coeffs())))

payload = dict(
    title='R2179-C multivariate MTP certificate on the subdivided-K4 family',
    H1='diamond K4-e, edges 01,02,03,12,13; terminals (0,1,2); interface (2,3)',
    transfer='T_c(H_L) = s^2 Q(v) + s X B(v,Y) + X^2 Q(Y); '
             's=prod(1+y)-prod(y), X=prod(y)',
    fixed_certificate=cert,
    per_L=rows,
    all_identities_hold=all(r['identity_holds'] for r in rows),
    all_three_certificates_coeffwise_nonnegative=all(
        cert[k]['all_nonneg'] for k in ('Q_v', 'B_v_Y', 'Q_Y')),
    conclusion='MTP (multivariate, coefficientwise) holds on K4 with one edge '
               'subdivided into a path of every length L>=1; the family contains '
               'a K4 minor, hence is outside the series-parallel closure',
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)

print('fixed certificate:')
for k in ('Q_v', 'B_v_Y', 'Q_Y'):
    print(' ', k, cert[k])
print('v:', cert['v_polys'])
print('Y:', cert['Y_polys'])
print('')
for r in rows:
    print(' L=%d identity=%s monomials=%d mincoeff=%d all_nonneg=%s s_nonneg=%s'
          % (r['L'], r['identity_holds'], r['n_monomials'], r['min_coeff_brute'],
             r['all_coeffs_nonneg'], r['s_all_nonneg']))
print('all identities:', payload['all_identities_hold'],
      '| all three certificates nonneg:', payload['all_three_certificates_coeffwise_nonnegative'])
print('JSON ->', OUT)
