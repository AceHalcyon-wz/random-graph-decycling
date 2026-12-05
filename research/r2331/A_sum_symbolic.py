# -*- coding: utf-8 -*-
"""Symbolic structure of [x^alpha] T_c on pure star graphs, via the closed-form
A coefficient of the eight-term lemma.

For alpha in {0,1,2}^{|U|}, let S2={e:alpha_e=2} (edges in both forests),
S1={e:alpha_e=1}.  Then
  [x^alpha] T_c = sum_{TF sqcup TG = S1} A(S2 u TF, S2 u TG),
where A is the explicit G^2-coefficient of polar(v_F, v_G) and v_F is the
five-class vector of the base factor family induced by the connected
components of the U-forest F_U.

If this sum factors into a square times a coefficientwise-positive polynomial,
MTP_star has an explicit algebraic proof.
"""
import json
import os
from itertools import combinations

import sympy as sp
import polar_general as pg
from base_edge_verify import star as star_poly, t as tv


def aggregate(facs):
    """(g,alpha,beta,gamma,eps,A,B,C,D) of a factor family, self-contained."""
    g, al, be, ga, ep = (sp.Integer(1),)+(sp.Integer(0),)*4
    A = B = C = D = sp.Integer(0)
    for gf, alf, bef, gaf, epf in facs:
        A, B, C, D = (sp.expand(gf*A+g*(bef+gaf)),
                      sp.expand(gf*B+g*(alf+gaf)),
                      sp.expand(gf*C+g*(alf+bef)),
                      sp.expand(gf*D+al*(bef+gaf)+be*(alf+gaf)
                                +ga*(alf+bef)))
        al, be, ga, ep = (sp.expand(gf*al+alf*g), sp.expand(gf*be+bef*g),
                          sp.expand(gf*ga+gaf*g), sp.expand(gf*ep+epf*g))
        g = sp.expand(gf*g)
    return (g, al, be, ga, ep, A, B, C, D)

p = sp.symbols('p0 p1 p2')
q = sp.symbols('q0 q1 q2')
r = sp.symbols('r0 r1 r2')
MULTS = [p, q, r]
V = [0, 1, 2]  # non-terminal vertex indices (global 3+v)
U_PATH = [(0, 1), (1, 2)]
U_TRI = [(0, 1), (1, 2), (0, 2)]

terms = dict(pg.py.terms())
A_gen = sp.expand(terms[(2, 0, 0, 0, 0, 0)])
KEYS = [pg.g1, pg.al1, pg.be1, pg.ga1, pg.ep1, pg.D1,
        pg.g2, pg.al2, pg.be2, pg.ga2, pg.ep2, pg.D2]


def is_forest(edge_set, U):
    par = list(range(3))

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


def fam_data(edge_set, U):
    """Aggregate (g,alpha,beta,gamma,eps,A,B,C,D) of the base factor family
    whose factors are the connected components of the U-forest edge_set."""
    adj = [[] for _ in range(3)]
    for i in edge_set:
        u, v = U[i]
        adj[u].append(v)
        adj[v].append(u)
    seen, blocks = set(), []
    for v in range(3):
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


def A_of(F, G, U):
    d1, d2 = fam_data(F, U), fam_data(G, U)
    vals = [d1[0], d1[1], d1[2], d1[3], d1[4], d1[8],
            d2[0], d2[1], d2[2], d2[3], d2[4], d2[8]]
    return sp.expand(A_gen.subs(dict(zip(KEYS, vals))))


def coefficient(alpha, U):
    S2 = frozenset(i for i, a in enumerate(alpha) if a == 2)
    S1 = [i for i, a in enumerate(alpha) if a == 1]
    total = sp.Integer(0)
    n = len(S1)
    for k in range(n+1):
        for TF in combinations(S1, k):
            F = frozenset(set(S2) | set(TF))
            G = frozenset(set(S2) | (set(S1)-set(TF)))
            if not (is_forest(F, U) and is_forest(G, U)):
                continue
            total += A_of(F, G, U)
    return sp.expand(total)


def main():
    rep = {'sympy': sp.__version__}
    for name, U in [('path2', U_PATH), ('triangle3', U_TRI)]:
        m = len(U)
        rec = {}
        for alpha in [tuple(a) for a in
                      __import__('itertools').product(range(3), repeat=m)]:
            if not is_forest(frozenset(i for i, a in enumerate(alpha)
                                       if a == 2), U):
                continue
            val = coefficient(alpha, U)
            if val == 0:
                rec[str(alpha)] = '0'
                continue
            py = sp.Poly(val, *(list(p)+list(q)+list(r)+[tv]))
            coeffs = [int(x) for x in py.coeffs()]
            rec[str(alpha)] = {
                'n_terms': len(coeffs), 'min': min(coeffs),
                'n_neg': sum(1 for x in coeffs if x < 0),
                'factor': str(sp.factor(val))[:220],
            }
            print(name, alpha, rec[str(alpha)]['n_terms'],
                  rec[str(alpha)]['min'], rec[str(alpha)]['n_neg'],
                  flush=True)
        rep[name] = rec
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'A_sum_symbolic.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print('done', flush=True)


if __name__ == '__main__':
    main()
