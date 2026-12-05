# -*- coding: utf-8 -*-
"""R2340: the Q-form identity.  For a family aggregate (g,al,be,ga,ep,D)
put u=al+ga, v=be+ga, w=ep+D-ga and Q=u*v-g*w.  Claim:
  (i)  Q(fam1 * fam2) = g2^2 Q(fam1) + g1^2 Q(fam2) + 2 g1 g2 ga1 ga2
       (exact polynomial identity), so Q >= 0 propagates through products;
  (ii) Q(star(P)) = P0*P2*t^2*(1+P0 t)(1+P2 t) >= 0 coefficientwise;
 hence Q(F) >= 0 for every U-forest F.  Also test whether the polar
coefficient A(F,G)=u1 v2+u2 v1-g1 w2-g2 w1 is itself coefficientwise
nonnegative on all forest pairs."""
import json
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from base_edge_verify import star as star_poly            # noqa: E402
from A_sum_general import fam_data, is_forest             # noqa: E402
from A_merge import A_of                                  # noqa: E402

g1, al1, be1, ga1, ep1, D1 = sp.symbols('g1 al1 be1 ga1 ep1 D1')
g2, al2, be2, ga2, ep2, D2 = sp.symbols('g2 al2 be2 ga2 ep2 D2')


def conv(d1, d2):
    g1_, al1_, be1_, ga1_, ep1_, D1_ = d1
    g2_, al2_, be2_, ga2_, ep2_, D2_ = d2
    g = g1_*g2_
    al = g2_*al1_+g1_*al2_
    be = g2_*be1_+g1_*be2_
    ga = g2_*ga1_+g1_*ga2_
    ep = g2_*ep1_+g1_*ep2_
    D = g2_*D1_+g1_*D2_+al1_*(be2_+ga2_)+be1_*(al2_+ga2_) \
        +ga1_*(al2_+be2_)
    return (g, al, be, ga, ep, D)


def Q(d):
    g, al, be, ga, ep, D = d
    u, v, w = al+ga, be+ga, ep+D-ga
    return sp.expand(u*v-g*w)


def A_pair(d1, d2):
    u1, v1 = d1[1]+d1[3], d1[2]+d1[3]
    u2, v2 = d2[1]+d2[3], d2[2]+d2[3]
    w1, w2 = d1[4]+d1[5]-d1[3], d2[4]+d2[5]-d2[3]
    return sp.expand(u1*v2+u2*v1-d1[0]*w2-d2[0]*w1)


def check_identity():
    d1 = (g1, al1, be1, ga1, ep1, D1)
    d2 = (g2, al2, be2, ga2, ep2, D2)
    lhs = Q(conv(d1, d2))
    rhs = sp.expand(g2**2*Q(d1)+g1**2*Q(d2)+2*g1*g2*ga1*ga2)
    return sp.expand(lhs-rhs) == 0, str(sp.factor(sp.expand(lhs)))


def check_local():
    P0, P1, P2 = sp.symbols('P0 P1 P2')
    s = star_poly((P0, P1, P2))
    d = (s[0], s[1], s[2], s[3], s[4], sp.Integer(0))
    Qs = sp.factor(Q(d))
    return str(Qs), sp.expand(Qs-P0*P2*tv**2*(1+P0*tv)*(1+P2*tv)) == 0


def forests(U, n):
    out = []
    for mask in range(1 << len(U)):
        F = frozenset(i for i in range(len(U)) if (mask >> i) & 1)
        if is_forest(F, U, n):
            out.append(F)
    return out


def check_case(name, U, n, rng, trials=20):
    FS = forests(U, n)
    rep = {'n_forests': len(FS), 'A_pair_neg': 0, 'Q_neg': 0,
           'A_pair_min': None, 'Q_min': None, 'pairs': 0}
    for tr in range(trials):
        M = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n)]
        DS = [fam_data(F, U, n, M) for F in FS]
        for d in DS:
            q = sp.Poly(Q(d), tv)
            mn = min(int(c) for c in q.coeffs())
            rep['Q_min'] = mn if rep['Q_min'] is None else min(rep['Q_min'], mn)
            if mn < 0:
                rep['Q_neg'] += 1
        for i in range(len(DS)):
            for j in range(i, len(DS)):
                a = sp.Poly(A_pair(DS[i], DS[j]), tv)
                mn = min(int(c) for c in a.coeffs())
                rep['A_pair_min'] = (mn if rep['A_pair_min'] is None
                                     else min(rep['A_pair_min'], mn))
                rep['pairs'] += 1
                if mn < 0:
                    rep['A_pair_neg'] += 1
    print(name, rep, flush=True)
    return rep


def main():
    ok, form = check_identity()
    qstar, qstar_ok = check_local()
    rep = {'identity_ok': ok, 'Q_product_form': form,
           'Q_star': qstar, 'Q_star_ok': qstar_ok, 'cases': {}}
    print(json.dumps({k: v for k, v in rep.items() if k != 'cases'},
                     ensure_ascii=False), flush=True)
    rng = random.Random(20261121)
    rep['cases']['P2'] = check_case('P2', [(0, 1), (1, 2)], 3, rng)
    rep['cases']['star3'] = check_case('star3', [(0, 1), (0, 2), (0, 3)],
                                      4, rng)
    rep['cases']['P3'] = check_case('P3', [(0, 1), (1, 2), (2, 3)], 4, rng)
    with open(os.path.join(HERE, 'q_identity.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
