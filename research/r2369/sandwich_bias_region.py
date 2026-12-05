# -*- coding: utf-8 -*-
"""R2370 gate: the sandwich, the e-bias case partition and the tight-locus localisation.

Notation (forest measure of G at weight t):
  p_n = P[u,v,w pairwise separated], p_a = P[u~v only], p_b = P[v~w only],
  p_c = P[u~w only], p_e = P[all three connected];  sum = 1.
  Delta/Z^2 = T_c/Z^2 = p_a p_b + p_c - p_e (p_c + p_n).

Claims tested exactly (Fraction, polynomials in t):
  (S1) sandwich   p_a p_b - p_e p_n <= T_c/Z^2 <= p_a p_b + p_c
  (S2) case A     p_e <= p_c  ==>  T_c/Z^2 >= p_a p_b + p_c (p_a+p_b+p_e) >= 0
  (S3) T_c >= 0
  (S4) every equality instance has p_e > p_c   (tight locus inside the e-bias region)
"""
import io
import itertools
import json
import os
import random
from fractions import Fraction

import u_gram_psd as g


def forest_classes(n, E, triple):
    return g.class_polys(n, E, triple)


def probs(cnt, t):
    vals = {L: g.poly_eval(cnt[L], t) for L in 'nabce'}
    Z = sum(vals.values())
    return {L: vals[L] / Z for L in vals}


def check_instance(n, E, triple, tvals, out):
    cnt = forest_classes(n, E, triple)
    for t in tvals:
        p = probs(cnt, t)
        pa, pb, pc, pe, pn = p['a'], p['b'], p['c'], p['e'], p['n']
        D = pa * pb + pc - pe * (pc + pn)
        lo = pa * pb - pe * pn
        hi = pa * pb + pc
        out['n'] = out.get('n', 0) + 1
        if D < 0:
            out['neg'] = out.get('neg', 0) + 1
        if not (lo <= D <= hi):
            out['sandwich_fail'] = out.get('sandwich_fail', 0) + 1
        if pe <= pc:
            out['caseA'] = out.get('caseA', 0) + 1
            slack = pa * pb + pc * (pa + pb + pe)
            if D < slack:
                out['caseA_slack_fail'] = out.get('caseA_slack_fail', 0) + 1
            if D == 0:
                out['caseA_zero'] = out.get('caseA_zero', 0) + 1
        else:
            out['caseB'] = out.get('caseB', 0) + 1
        if D == 0:
            out['zero'] = out.get('zero', 0) + 1
            if not (pe > pc):
                out['zero_outside_bias'] = out.get('zero_outside_bias', 0) + 1


def all_graphs(n):
    allE = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for m in range(0, len(allE) + 1):
        for comb in itertools.combinations(allE, m):
            yield list(comb)


def main():
    tvals = [Fraction(1), Fraction(2), Fraction(1, 2)]
    out = {}
    # n = 4 all graphs, all ordered triples
    for E in all_graphs(4):
        for tri in itertools.permutations(range(4), 3):
            check_instance(4, E, tri, tvals, out)
    print('n=4 done', out)

    random.seed(20261108)
    for n in (5, 6, 7, 8):
        allE = [(i, j) for i in range(n) for j in range(i + 1, n)]
        cnt = 0
        for _ in range(90):
            m = random.randint(n - 1, min(len(allE), 10))
            E = random.sample(allE, m)
            if len({x for e in E for x in e}) != n:
                continue
            tri = random.sample(range(n), 3)
            check_instance(n, E, tri, tvals, out)
            cnt += 1
        print('n=%d sampled %d' % (n, cnt))

    # trees: check that equality at a median configuration lies in the e-bias region
    import networkx as nx
    tree_stats = 0
    for n in (5, 6, 7, 8):
        for _ in range(30):
            T = nx.random_labeled_tree(n, seed=random.randint(0, 10 ** 9))
            E = [(min(u, v), max(u, v)) for u, v in T.edges()]
            tri = random.sample(range(n), 3)
            cnt = forest_classes(n, E, tri)
            for t in tvals:
                p = probs(cnt, t)
                pa, pb, pc, pe, pn = p['a'], p['b'], p['c'], p['e'], p['n']
                D = pa * pb + pc - pe * (pc + pn)
                if D == 0 and not (pe > pc):
                    out['tree_zero_outside_bias'] = out.get('tree_zero_outside_bias', 0) + 1
                tree_stats += 1
    print('tree instances', tree_stats, out)

    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    path = os.path.join(base, 'decycling_results', 'finiten', 'r2370_sandwich_bias_region.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with io.open(path, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print('written', path)


if __name__ == '__main__':
    main()
