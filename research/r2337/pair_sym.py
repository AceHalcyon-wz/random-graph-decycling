# -*- coding: utf-8 -*-
"""R2340: symmetrized pair lemma test.
For forests F,H of U-e and w_H = agg_{U/e}(H), test
   B(v_F,w_H) + B(v_H,w_F) >= 0   (off-diagonal),
   B(v_F,w_F) >= 0                (diagonal).
If all hold, the cross lemma follows by grouping pairs with F+H=S."""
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


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else 'P2'
    cases = {
        'P2': ([(0, 1), (1, 2)], 3),
        'P3': ([(0, 1), (1, 2), (2, 3)], 4),
        'tri': ([(0, 1), (1, 2), (0, 2)], 3),
        'star3': ([(0, 1), (0, 2), (0, 3)], 4),
    }
    E, n = cases[which]
    MULTS = [sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)) for v in range(n)]
    msyms = [s for tup in MULTS for s in tup]+[tv]
    rep = {}
    for k in range(len(E)):
        Em = [E[i] for i in range(len(E)) if i != k]
        Ec, nc = contract(E, n, k)
        a, b = E[k]
        ml = []
        for v in range(n):
            if v == b:
                continue
            ml.append(tuple(sp.expand(MULTS[a][i]+MULTS[b][i])
                            for i in range(3)) if v == a else MULTS[v])
        FS = forests(Em, n)
        AGm = [fam_data(F, Em, n, MULTS) for F in FS]
        AGc = [fam_data(F, Ec, nc, ml) for F in FS]
        off = {'pairs': 0, 'neg': 0, 'min': None}
        diag = {'pairs': 0, 'neg': 0, 'min': None}
        for i in range(len(FS)):
            for j in range(i+1, len(FS)):
                val = sp.expand(Bv(AGm[i], AGc[j])+Bv(AGm[j], AGc[i]))
                vals = [int(x) for x in sp.Poly(val, *msyms).coeffs()]
                off['pairs'] += 1
                mn = min(vals)
                off['min'] = mn if off['min'] is None else min(off['min'], mn)
                if mn < 0:
                    off['neg'] += 1
            val = Bv(AGm[i], AGc[i])
            vals = [int(x) for x in sp.Poly(val, *msyms).coeffs()]
            diag['pairs'] += 1
            mn = min(vals)
            diag['min'] = mn if diag['min'] is None else min(diag['min'], mn)
            if mn < 0:
                diag['neg'] += 1
        rep['e%d' % k] = {'off': off, 'diag': diag}
        print(which, 'edge', k, rep['e%d' % k], flush=True)
    with open(os.path.join(HERE, 'pair_sym_%s.json' % which), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
