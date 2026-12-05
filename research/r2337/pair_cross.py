# -*- coding: utf-8 -*-
"""R2340: pair-level test for the cross lemma.

Cross(U,e) = B(V_{U-e}, M_e V_{U-e}) = sum_{F,H forests of U-e}
z^{F+H} B( agg_{U-e}(F), agg_{U/e}(H) ).
Test whether every pair is coefficientwise nonnegative (pointwise route),
with shared and with independent multiplicities."""
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from A_sum_general import fam_data, is_forest             # noqa: E402

m0, m1, m2 = sp.symbols('m0 m1 m2')


def forests(E, n):
    out = []
    for mask in range(1 << len(E)):
        F = frozenset(i for i in range(len(E)) if (mask >> i) & 1)
        if is_forest(F, E, n):
            out.append(F)
    return out


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


def contract(E, n, k):
    a, b = E[k]
    newlab, nxt = {}, 0
    for v in range(n):
        if v == b:
            continue
        newlab[v] = nxt
        nxt += 1
    newlab[b] = newlab[a]
    En = [(newlab[u], newlab[v]) for i, (u, v) in enumerate(E) if i != k]
    return En, nxt


def signtest(poly, syms):
    py = sp.Poly(poly, *syms)
    vals = [int(x) for x in py.coeffs()]
    return len(vals), min(vals), sum(1 for x in vals if x < 0)


def check(name, E, n, k, shared=True):
    MULTS = ([(m0, m1, m2)]*n if shared else
             [sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)) for v in range(n)])
    Em = [E[i] for i in range(len(E)) if i != k]
    Ec, nc = contract(E, n, k)
    a, b = E[k]
    ml = []
    for v in range(n):
        if v == b:
            continue
        ml.append(tuple(sp.expand(MULTS[a][i]+MULTS[b][i]) for i in range(3))
                  if v == a else MULTS[v])
    FS = forests(Em, n)
    syms = ([s for tup in MULTS for s in tup] if not shared else [m0, m1, m2])
    syms = syms+[tv]
    rep = {'n_forests': len(FS), 'neg_pairs': 0, 'pairs': 0,
           'min': None, 'worst': None}
    AGm = [fam_data(H, Em, n, MULTS) for H in FS]
    AGc = [fam_data(H, Ec, nc, ml) for H in FS]
    for i, F in enumerate(FS):
        for j, H in enumerate(FS):
            val = Bv(AGm[i], AGc[j])
            nt, mn, nn = signtest(val, syms)
            rep['pairs'] += 1
            rep['min'] = mn if rep['min'] is None else min(rep['min'], mn)
            if nn:
                rep['neg_pairs'] += 1
                if rep['worst'] is None or mn < rep['worst'][0]:
                    rep['worst'] = (mn, sorted(F), sorted(H))
    print(name, 'edge', k, 'shared', shared, rep, flush=True)
    return rep


def main():
    rep = {}
    for shared in (True, False):
        tag = 'shared' if shared else 'indep'
        rep['P2_'+tag] = check('P2', [(0, 1), (1, 2)], 3, 0, shared)
        rep['P2b_'+tag] = check('P2', [(0, 1), (1, 2)], 3, 1, shared)
        if not shared:
            break
    with open(os.path.join(HERE, 'pair_cross.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
