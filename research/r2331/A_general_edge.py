# -*- coding: utf-8 -*-
"""FINAL DECISIVE TEST.  On the EDGE-LEVEL multivariate ring (one variable
w_{v,i} for each bottom star v and terminal i), test whether the sole
remaining coefficient A of the eight-term lemma is coefficientwise
nonnegative for ARBITRARY pairs of base factor families (arbitrary block
partitions of the same bottom vertex set).

If A >= 0 for all such pairs, then polar(v_S, v_S') >= 0 for every pair of
deletion-contraction branches, and
    T_c(H) = Q(sum_S w^S v_S) = sum_{S,S'} w^{S+S'} polar(v_S,v_S') >= 0
for EVERY graph H in the edge-level ring.  Specialising all w_e = t gives
T_c >=_coeff 0, i.e. K, hence the (L) half of P1a.

This is the unified root: epsilon's edge support is retained, so
W_f = eps_f(g_f-1) holds monomial-to-monomial and no fake negative appears.
"""
import json
import os
import random
from itertools import combinations

import sympy as sp
import polar_general as pg

terms = dict(pg.py.terms())
A_gen = sp.expand(terms[(2, 0, 0, 0, 0, 0)])
KEYS = [pg.g1, pg.al1, pg.be1, pg.ga1, pg.ep1, pg.D1,
        pg.g2, pg.al2, pg.be2, pg.ga2, pg.ep2, pg.D2]

t = sp.symbols('t')


def build(n):
    m = sp.symbols('m0:%d_0' % n)  # placeholder
    P = [sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)) for v in range(n)]
    W = [sp.symbols('w%d_0 w%d_1 w%d_2' % (v, v, v)) for v in range(n)]
    return P, W


def block_factor(B, P, W):
    L = [sum(P[v][i]*W[v][i] for v in B) for i in range(3)]
    return (sp.expand(1+L[0]+L[1]+L[2]),
            sp.expand(L[0]*L[1]), sp.expand(L[1]*L[2]),
            sp.expand(L[0]*L[2]), sp.expand(L[0]*L[1]*L[2]))


def aggregate(facs):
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
    return (g, al, be, ga, ep, D)


def partitions(n):
    """all set partitions of range(n) as sorted tuples of frozensets."""
    def rec(i, cur):
        if i == n:
            yield tuple(sorted((frozenset(x) for x in cur), key=sorted))
            return
        for j in range(len(cur)):
            cur[j].append(i)
            yield from rec(i+1, cur)
            cur[j].pop()
        cur.append([i])
        yield from rec(i+1, cur)
        cur.pop()
    yield from rec(1, [[0]])


def fam(part, P, W):
    return aggregate([block_factor(B, P, W) for B in part])


def A_of(d1, d2):
    return sp.expand(A_gen.subs(dict(zip(KEYS, list(d1)+list(d2)))))


def main():
    rng = random.Random(20261206)
    rep = {'sympy': sp.__version__, 'cases': []}
    for n in (2, 3):
        P, W = build(n)
        syms = sum((list(x) for x in P), []) + sum((list(x) for x in W), [])
        parts = list(partitions(n))
        fams = {p: fam(p, P, W) for p in parts}
        neg = 0
        total = 0
        examples = []
        for p1 in parts:
            for p2 in parts:
                if p1 > p2:      # A is symmetric in the two families
                    continue
                val = A_of(fams[p1], fams[p2])
                total += 1
                if val == 0:
                    continue
                py = sp.Poly(val, *syms)
                cs = [int(x) for x in py.coeffs()]
                if min(cs) < 0:
                    neg += 1
                    if len(examples) < 5:
                        examples.append({'p1': str(p1), 'p2': str(p2),
                                         'min': min(cs),
                                         'n_neg': sum(1 for x in cs if x < 0)})
        rep['cases'].append({'n': n, 'partitions': len(parts),
                             'pairs': total, 'negative': neg,
                             'examples': examples})
        print('n', n, 'pairs', total, 'negative', neg, flush=True)
    rep['summary'] = {'all_pairs_nonnegative':
                      all(x['negative'] == 0 for x in rep['cases']),
                      'total_pairs': sum(x['pairs'] for x in rep['cases'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'A_general_edge.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['cases']:
        if x['negative']:
            print('NEG n=', x['n'], x['examples'][:3], flush=True)


if __name__ == '__main__':
    main()
