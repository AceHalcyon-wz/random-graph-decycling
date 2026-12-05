# -*- coding: utf-8 -*-
"""R2371 gate: per-edge monotonicity of the Kahn gap.

Phi(t) = Z_A Z_B - Z_1 Z   (uniform edge weight t; Phi(0)=0)
t Phi'(t) = sum_e d_e Phi(t)      (homogeneity identity)
d_e Phi = (d_e Z_A) Z_B + Z_A (d_e Z_B) - (d_e Z_1) Z - Z_1 (d_e Z),
d_e Z_pi = sum_{F in pi, e in F} t^{|F|-1}.

Claim under test: d_e Phi >= 0 for every edge e and every t > 0.
This would give Phi' >= 0 hence Phi >= 0 (Kahn) since Phi(0)=0.
"""
import io
import itertools
import json
import os
import random
import sympy as sp


def f(p, x):
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


def enumerate_forests(n, E, terms=(0, 1, 2)):
    m = len(E)
    out = []
    for mask in range(1 << m):
        p = list(range(n))
        ok = True
        for i in range(m):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = f(p, a), f(p, b)
                if ra == rb:
                    ok = False
                    break
                p[rb] = ra
        if not ok:
            continue
        u, v, w = (f(p, q) for q in terms)
        if u != v and v != w and u != w:
            cl = 'n'
        elif u == v and v == w:
            cl = 'e'
        elif u == v:
            cl = 'a'
        elif v == w:
            cl = 'b'
        else:
            cl = 'c'
        out.append((mask, cl))
    return out


def gap_data(n, E, t):
    fl = enumerate_forests(n, E)
    m = len(E)
    Z = sp.Integer(0)
    ZA = sp.Integer(0)
    ZB = sp.Integer(0)
    Z1 = sp.Integer(0)
    dZ = [sp.Integer(0)] * m
    dZA = [sp.Integer(0)] * m
    dZB = [sp.Integer(0)] * m
    dZ1 = [sp.Integer(0)] * m
    for mask, cl in fl:
        d = bin(mask).count('1')
        w = t ** d
        Z += w
        if cl in ('n', 'b', 'c'):
            ZA += w
        if cl in ('n', 'a', 'c'):
            ZB += w
        if cl == 'n':
            Z1 += w
        for i in range(m):
            if (mask >> i) & 1:
                wm = t ** (d - 1)
                dZ[i] += wm
                if cl in ('n', 'b', 'c'):
                    dZA[i] += wm
                if cl in ('n', 'a', 'c'):
                    dZB[i] += wm
                if cl == 'n':
                    dZ1[i] += wm
    Phi = sp.expand(ZA * ZB - Z1 * Z)
    dPhi = [sp.expand(dZA[i] * ZB + ZA * dZB[i] - dZ1[i] * Z - Z1 * dZ[i]) for i in range(m)]
    return Phi, dPhi


def main():
    random.seed(20261108)
    cases = []
    allE4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    for m in range(1, 7):
        for c in itertools.combinations(allE4, m):
            cases.append((4, list(c)))
    for n in (5, 6, 7):
        allE = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(30):
            m = random.randint(n - 1, min(len(allE), 9))
            E = random.sample(allE, m)
            if len({x for e in E for x in e}) != n:
                continue
            cases.append((n, E))

    t = sp.Symbol('t')
    stats = dict(cases=0, edges=0, homog_fail=0, per_edge_neg=0, phi_monotone_fail=0)
    negatives = []
    for (n, E) in cases:
        Phi, dPhi = gap_data(n, E, t)
        stats['cases'] += 1
        stats['edges'] += len(E)
        # homogeneity identity
        lhs = sp.expand(sp.diff(Phi, t))
        rhs = sp.expand(sum(dPhi))
        if sp.simplify(lhs - rhs) != 0:
            stats['homog_fail'] += 1
        grid = [sp.Rational(k, 6) for k in range(1, 25)]
        for i, d in enumerate(dPhi):
            vals = [d.subs(t, x) for x in grid]
            if any(v < 0 for v in vals):
                stats['per_edge_neg'] += 1
                if len(negatives) < 6:
                    negatives.append(dict(n=n, E=E, e=E[i], dPhi=sp.factor(d)))
        if any(Phi.subs(t, x) < 0 for x in grid):
            stats['phi_monotone_fail'] += 1

    out = dict(stats=stats, negatives=[dict(n=x['n'], E=x['E'], e=list(x['e']), dPhi=str(x['dPhi'])) for x in negatives])
    print(json.dumps(stats, indent=1))
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    p = os.path.join(base, 'decycling_results', 'finiten', 'r2371_per_edge_gap.json')
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with io.open(p, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print('written', p)


if __name__ == '__main__':
    main()
