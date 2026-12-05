# -*- coding: utf-8 -*-
"""R2340: dump factored symmetrized-pair quantities for P2, independent mults."""
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from A_sum_general import fam_data, is_forest             # noqa: E402

m = [sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)) for v in range(3)]


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


E = [(0, 1), (1, 2)]
n = 3
k = 0
Em = [E[i] for i in range(len(E)) if i != k]
# contract 0,1
Ec = [(0, 1)]  # vertices: [01], 2
ml = [tuple(sp.expand(m[0][i]+m[1][i]) for i in range(3)), m[2]]
FS = [frozenset(), frozenset({0})]
AGm = [fam_data(F, Em, n, m) for F in FS]
AGc = [fam_data(F, Ec, 2, ml) for F in FS]
print('v_empty =', AGm[0], flush=True)
print('w_empty =', AGc[0], flush=True)
print('v_e     =', AGm[1], flush=True)
print('w_e     =', AGc[1], flush=True)
for (i, j, tag) in [(0, 0, 'D0'), (1, 1, 'D1'), (0, 1, 'OFF')]:
    if tag == 'OFF':
        val = sp.expand(Bv(AGm[0], AGc[1])+Bv(AGm[1], AGc[0]))
    else:
        val = Bv(AGm[i], AGc[i])
    vals = [int(x) for x in sp.Poly(val, *[s for t in m for s in t], tv).coeffs()]
    print(tag, 'terms', len(vals), 'min', min(vals), 'neg',
          sum(1 for x in vals if x < 0), flush=True)
    print(tag, 'factor =', sp.factor(val), flush=True)
