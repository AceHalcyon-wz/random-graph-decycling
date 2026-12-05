"""Decisive test on theta(2,2,2): bracket vs direct-five-types vs contraction Phi."""
import sys
import numpy as np
sys.path.insert(0, '.')
from type_engine import five_types, delta_poly
from b_c_structure import delta_of, contract_labels, Zof, pmul, padd, psub, shift

def theta(a, b, c):
    nn = 2
    paths = []
    for L in (a, b, c):
        vs = [0]
        for _ in range(L - 1):
            vs.append(nn); nn += 1
        vs.append(1)
        paths.append(vs)
    ee = []
    for vs in paths:
        for i in range(len(vs) - 1):
            ee.append((vs[i], vs[i + 1]))
    return nn, ee, paths

def Z_of_labels(n, edges, labels):
    n2, e2 = contract_labels(n, edges, labels)
    return Zof(n2, e2)

n, ee, paths = theta(2, 2, 2)
lab = [(a, b, i) for i, (a, b) in enumerate(ee)]
le, lf, lg = 0, 2, 4
B = psub(padd(pmul(Z_of_labels(n, lab, {le}), Z_of_labels(n, lab, {lf, lg})),
              pmul(Z_of_labels(n, lab, {lf}), Z_of_labels(n, lab, {le, lg}))),
         padd(pmul(Z_of_labels(n, lab, {lg}), Z_of_labels(n, lab, {le, lf})),
              pmul(Z_of_labels(n, lab, set()), Z_of_labels(n, lab, {le, lf, lg}))))
print('bracket      =', B[:12])
print('hand pqD     =', pmul([0] + [1, 1], pmul([0, 0] + [2, 4, 2], [1, 2]))[:12])

# direct formula with five_types and correct terminal images
def delta_te(n, edges, u, v, w):
    d, ok, _ = delta_poly(n, edges, u, v, w)
    return list(d), ok

def images(n, edges, labels, pts):
    n2, e2 = contract_labels(n, edges, labels)
    # recompute the component map
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for (a, b, l) in edges:
        if l in labels:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: i for i, v in enumerate(verts)}
    return [idx[find(p)] for p in pts]

# terminals: e=(0,2) -> u=2, v=0; f=(0,3) -> w=3
pts = [2, 0, 3]
dH, ok0 = delta_te(n, [(a, b) for a, b in ee], *pts)
keep = [x for x in lab if x[2] != lg]
n1, e1 = contract_labels(n, lab, {lg})
pts1 = images(n, lab, {lg}, pts)
dHg_, ok1 = delta_te(n1, [(a, b) for a, b, _ in e1], *pts1)
n2, e2 = contract_labels(n, keep, set())
dHmg, ok2 = delta_te(n2, [(a, b) for a, b, _ in e2], *pts)
t2dHg = shift(dHg_, 2)
num = padd(psub(dH, dHmg), t2dHg)
print('direct five-types numerator =', num[:12])
print('phi_direct = /t:', shift(num, -1)[:12])
print('phi_contract delta_of =', shift(padd(psub(delta_of(n, lab, le, lf),

      delta_of(n2, keep, le, lf)), shift(delta_of(n1, e1, le, lf), 2)), -1)[:12])
