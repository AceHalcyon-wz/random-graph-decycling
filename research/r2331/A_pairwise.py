# -*- coding: utf-8 -*-
"""DECISIVE TEST: is A(F_U, G_U) coefficientwise nonnegative for EVERY
complementary partition F_U sqcup G_U = U of a tree U (both families partition
the SAME vertex set)?  If yes, [x^alpha] T_c = (1/2) sum_{T_F} A >= 0 follows
TERM BY TERM, giving MTP_star, K, and the (L) half of P1a.

Earlier negative tests (polar_shape.py) used two ARBITRARY factor families
that do not share the same vertex set; those are off-domain here.
"""
import json
import os
from itertools import combinations

import sympy as sp
import polar_general as pg
from base_edge_verify import star as star_poly, t as tv
from A_sum_general import fam_data, is_forest

m0, m1, m2 = sp.symbols('m0 m1 m2')
terms = dict(pg.py.terms())
A_gen = sp.expand(terms[(2, 0, 0, 0, 0, 0)])
KEYS = [pg.g1, pg.al1, pg.be1, pg.ga1, pg.ep1, pg.D1,
        pg.g2, pg.al2, pg.be2, pg.ga2, pg.ep2, pg.D2]


def A_of(d1, d2):
    return sp.expand(A_gen.subs(dict(zip(KEYS, list(d1)+list(d2)))))


def pair_A(U, n, MULTS, TF):
    F = frozenset(TF)
    G = frozenset(set(range(len(U)))-set(TF))
    if not (is_forest(F, U, n) and is_forest(G, U, n)):
        return None
    return A_of(fam_data(F, U, n, MULTS),
                fam_data(G, U, n, MULTS))


def main():
    rep = {'sympy': sp.__version__}
    cases = [
        ('P1', [(0, 1)], 2),
        ('P2', [(0, 1), (1, 2)], 3),
        ('P3', [(0, 1), (1, 2), (2, 3)], 4),
        ('P4', [(0, 1), (1, 2), (2, 3), (3, 4)], 5),
    ]
    for name, U, n in cases:
        MULTS = [(m0, m1, m2)]*n
        neg = []
        total = 0
        for k in range(len(U)+1):
            for TF in combinations(range(len(U)), k):
                val = pair_A(U, n, MULTS, TF)
                if val is None:
                    continue
                total += 1
                if val == 0:
                    continue
                py = sp.Poly(val, m0, m1, m2, tv)
                cs = [int(x) for x in py.coeffs()]
                if min(cs) < 0:
                    neg.append({'TF': TF, 'min': min(cs),
                                'n_neg': sum(1 for x in cs if x < 0)})
                    print(name, TF, 'NEG', min(cs), flush=True)
        rep[name] = {'pairs': total, 'negative_pairs': len(neg),
                     'all_pairwise_nonnegative': len(neg) == 0,
                     'examples': neg[:5]}
        print('==', name, total, 'pairs,', len(neg), 'negative', flush=True)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'A_pairwise.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: {kk: vv for kk, vv in v.items()
                          if kk != 'examples'} for k, v in rep.items()
                      if k != 'sympy'}, ensure_ascii=False, indent=1),
          flush=True)


if __name__ == '__main__':
    main()
