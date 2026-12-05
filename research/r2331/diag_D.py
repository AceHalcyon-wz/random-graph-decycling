# -*- coding: utf-8 -*-
"""Diagnose the mismatch between brute D_{h,g} and the factor-model formula."""
import sympy as sp
from base_edge_verify import t, forest_classes, tc_from_classes
from D_hg_brute import make_H, contract, delete, ch, tc, D_model

pv, qv, rv, sv = (0, 0, 0), (0, 0, 0), (0, 0, 0), (0, 0, 0)
facs = {'b01': 0, 'b12': 0, 'b02': 0, 'stars': []}
# use the exact case-0 random draws from the battery
import random
rng = random.Random(20261110)
for case in range(1):
    pv = tuple(rng.randint(0, 1) for _ in range(3))
    qv = tuple(rng.randint(0, 1) for _ in range(3))
    rv = tuple(rng.randint(0, 1) for _ in range(3))
    sv = tuple(rng.randint(0, 1) for _ in range(3))
    facs = {'b01': rng.randint(0, 1), 'b12': rng.randint(0, 1),
            'b02': rng.randint(0, 1), 'stars': []}
print('case0', pv, qv, rv, sv, facs)

H = make_H(pv, qv, rv, sv, facs, 'shared')
h, g = (3, 4), (4, 5)
print('H', H)
A = delete(delete(H, g), h)          # (H-g)-h
B = contract(contract(H, g), h)      # (H/g)/h
C = delete(contract(H, g), h)        # (H/g)-h
Dg = contract(delete(H, g), h)       # (H-g)/h
print('A', A)
print('B', B)
print('C', C)
print('D', Dg)


def cl(e):
    return [x.as_expr() for x in forest_classes(e)]


def pol(u, v):
    # u,v = [n,a,b,c,e]
    XA = lambda z: z[0]+z[2]+z[3]
    YB = lambda z: z[0]+z[1]+z[3]
    ZT = lambda z: sum(z)
    return sp.expand(XA(u)*YB(v)+XA(v)*YB(u)-u[0]*ZT(v)-v[0]*ZT(u))


for name, e in [('A', A), ('B', B), ('C', C), ('D', Dg)]:
    print(name, cl(e))

Dbrute_pol = sp.expand(pol(cl(A), cl(B))+pol(cl(C), cl(Dg)))
chH = ch(H, h)
ch0 = ch(delete(H, g), h)
ch1 = ch(contract(H, g), h)
Dbrute = sp.expand((chH.as_expr()-ch0.as_expr()-t**2*ch1.as_expr())/t)
print('D brute from recurrence =', Dbrute)
print('D brute from four graphs =', Dbrute_pol)
print('diff =', sp.expand(Dbrute-Dbrute_pol))
dm = D_model(pv, qv, rv, facs, 'shared')
print('D model =', dm.as_expr())
print('diff(model, four graphs) =', sp.expand(dm.as_expr()-Dbrute_pol))
