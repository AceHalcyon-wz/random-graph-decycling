# -*- coding: utf-8 -*-
"""Parameterised symbolic computation of sum_{T_F} A for arbitrary number of
non-terminal vertices and arbitrary U, to find the closed form / recurrence
of [x^alpha] T_c on pure star graphs.
"""
import json
import os
from itertools import combinations, product

import sympy as sp
import polar_general as pg
from base_edge_verify import star as star_poly, t as tv
from A_merge import aggregate, A_of


def build_mults(n, shared=True):
    if shared:
        m = sp.symbols('m0 m1 m2')
        return [m]*n
    return [sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)) for v in range(n)]


def is_forest(edge_set, U, n):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in edge_set:
        u, v = U[i]
        ru, rv = find(u), find(v)
        if ru == rv:
            return False
        par[ru] = rv
    return True


def fam_data(edge_set, U, n, MULTS):
    adj = [[] for _ in range(n)]
    for i in edge_set:
        u, v = U[i]
        adj[u].append(v)
        adj[v].append(u)
    seen, blocks = set(), []
    for v in range(n):
        if v in seen:
            continue
        stack, comp = [v], []
        seen.add(v)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        blocks.append(comp)
    facs = []
    for B in blocks:
        M = [sum(MULTS[v][i] for v in B) for i in range(3)]
        facs.append(star_poly(tuple(M)))
    return aggregate(facs)


def coefficient(alpha, U, n, MULTS):
    S2 = frozenset(i for i, a in enumerate(alpha) if a == 2)
    S1 = [i for i, a in enumerate(alpha) if a == 1]
    total = sp.Integer(0)
    for k in range(len(S1)+1):
        for TF in combinations(S1, k):
            F = frozenset(set(S2) | set(TF))
            G = frozenset(set(S2) | (set(S1)-set(TF)))
            if not (is_forest(F, U, n) and is_forest(G, U, n)):
                continue
            total += A_of(fam_data(F, U, n, MULTS),
                          fam_data(G, U, n, MULTS))
    return sp.expand(total)


def main():
    rep = {'sympy': sp.__version__}
    cases = [
        ('path1', 2, [(0, 1)], (1,)),
        ('path2', 3, [(0, 1), (1, 2)], (1, 1)),
        ('path3', 4, [(0, 1), (1, 2), (2, 3)], (1, 1, 1)),
        ('path4', 5, [(0, 1), (1, 2), (2, 3), (3, 4)], (1, 1, 1, 1)),
        ('path5', 6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)],
         (1, 1, 1, 1, 1)),
        ('path6', 7, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)],
         (1, 1, 1, 1, 1, 1)),
        ('path3_all2', 4, [(0, 1), (1, 2), (2, 3)], (2, 2, 2)),
    ]
    for name, n, U, alpha in cases:
        MULTS = build_mults(n, shared=True)
        syms = list(sp.symbols('m0 m1 m2'))+[tv]
        val = coefficient(alpha, U, n, MULTS)
        if val == 0:
            rep[name] = {'zero': True}
            print(name, 'zero', flush=True)
            continue
        py = sp.Poly(val, *syms)
        coeffs = [int(x) for x in py.coeffs()]
        fac = sp.factor(val)
        rep[name] = {'n_terms': len(coeffs), 'min': min(coeffs),
                     'n_neg': sum(1 for x in coeffs if x < 0),
                     'factor': str(fac),
                     'poly': str(val)}
        print(name, rep[name]['n_terms'], rep[name]['min'],
              rep[name]['n_neg'], flush=True)
        print('  factor', rep[name]['factor'][:300], flush=True)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'A_sum_general.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
