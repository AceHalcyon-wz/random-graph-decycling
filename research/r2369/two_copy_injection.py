# -*- coding: utf-8 -*-
"""R2370 probe: two-copy union-compatibility injection.

Domain pairs (F,G): F forest of class n (u,v,w pairwise separated), G any forest,
weight t^{|F|+|G|}.  Map (F,G) -> (F1,F2) = (F union G, F).
  F2 = F is a forest with u !~ v      -> F2 in A
  F1 = F union G forest, superset of F -> v !~ w -> F1 in B
  injective: F = F2, G = F1 minus F2 ;  weight t^{|F1|+|F2|} = t^{2|F|+|G|}
Hence for t >= 1 :   C(t) <= Z_A Z_B ,   where
  C(t) = sum_{F class n} sum_{G : F union G is a forest} t^{|F|+|G|}.
Test this inequality exactly (Fraction, and as polynomials in t).
"""
import itertools
import json
import os
import sympy as sp


def dsu_find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


def classify(n, edges, terms=(0, 1, 2)):
    p = list(range(n))
    for a, b in edges:
        ra, rb = dsu_find(p, a), dsu_find(p, b)
        if ra == rb:
            return None
        p[rb] = ra
    u, v, w = (dsu_find(p, q) for q in terms)
    if u != v and v != w and u != w:
        return 'n'
    if u == v and v == w:
        return 'e'
    if u == v:
        return 'a'
    if v == w:
        return 'b'
    return 'c'


def forests(n, edges):
    m = len(edges)
    for mask in range(1 << m):
        sub = [edges[i] for i in range(m) if (mask >> i) & 1]
        cl = classify(n, sub)
        if cl is not None:
            yield mask, sub, cl


def is_forest_set(n, edges, mask):
    p = list(range(n))
    for i in range(len(edges)):
        if (mask >> i) & 1:
            a, b = edges[i]
            ra, rb = dsu_find(p, a), dsu_find(p, b)
            if ra == rb:
                return False
            p[rb] = ra
    return True


def check(n, E, t):
    fl = list(forests(n, E))
    Z = sp.Integer(0)
    ZA = sp.Integer(0)
    ZB = sp.Integer(0)
    Z1 = sp.Integer(0)
    for mask, sub, cl in fl:
        w = t ** len(sub)
        Z += w
        if cl in ('n', 'b', 'c'):
            ZA += w
        if cl in ('n', 'a', 'c'):
            ZB += w
        if cl == 'n':
            Z1 += w
    # C
    C = sp.Integer(0)
    for maskF, subF, clF in fl:
        if clF != 'n':
            continue
        for maskG, subG, clG in fl:
            if is_forest_set(n, E, maskF | maskG):
                C += t ** (len(subF) + len(subG))
    res = sp.expand(ZA * ZB - C)
    poly = sp.Poly(res, t)
    coef_ok = all(c >= 0 for c in poly.all_coeffs())
    return dict(Z=Z, ZA=ZA, ZB=ZB, Z1=Z1, C=C, AB=ZA * ZB, res=res, coef_ok=coef_ok)


def main():
    cases = {
        'K3': (3, [(0, 1), (1, 2), (0, 2)]),
        'P4': (4, [(0, 1), (1, 2), (2, 3)]),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        'diamond': (4, [(0, 1), (1, 2), (0, 2), (0, 3), (3, 2)]),
        'K4': (4, [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]),
        'K23': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
        'K33': (6, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5)]),
    }
    t = sp.Symbol('t')
    out = {}
    for name, (n, E) in cases.items():
        if len(E) > 9:
            continue
        r = check(n, E, t)
        out[name] = dict(Z=str(r['Z']), ZA=str(r['ZA']), ZB=str(r['ZB']), Z1=str(r['Z1']),
                         C=str(sp.expand(r['C'])), AB=str(sp.expand(r['AB'])),
                         residual=str(sp.expand(r['AB'] - r['C'])),
                         ratio_at_1=str(sp.nsimplify((r['C'] / r['AB']).subs(t, 1)),
                                        ),
                         ratio_at_3=str(sp.nsimplify((r['C'] / r['AB']).subs(t, 3)))
                         )
        print(name, 'AB-C =', sp.factor(sp.expand(r['AB'] - r['C'])))
    print(json.dumps(out, indent=1)[:3000])
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    p = os.path.join(base, 'decycling_results', 'finiten', 'r2370_two_copy_injection.json')
    os.makedirs(os.path.dirname(p), exist_ok=True)
    import io
    with io.open(p, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print('written', p)


if __name__ == '__main__':
    main()
