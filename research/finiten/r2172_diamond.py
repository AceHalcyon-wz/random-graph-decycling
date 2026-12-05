# -*- coding: utf-8 -*-
"""Check the diamond's in-triangle triples against the tree-ear expectation
(1+2t)^2 (t+t^2) = t(1+t)(1+2t)^2, and list per-orbit representatives."""
import sys, itertools
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp, tc_from_classes

t = sp.symbols('t')
n = 4
E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]   # diamond, missing 23

if __name__ == '__main__':
    for tr in [(0, 2, 1), (1, 2, 0), (0, 1, 2), (2, 0, 1),
               (0, 3, 1), (1, 3, 0), (0, 1, 3), (3, 0, 1),
               (0, 2, 3), (2, 0, 3), (0, 3, 2), (3, 0, 2)]:
        Zc, C = classes(n, E, *tr)
        Tc = sp.expand(tc_from_classes(C, t))
        pred = sp.expand(t * (1 + t) * (1 + 2 * t) ** 2)
        print(tr, 'T_c =', Tc, ' ear_pred_match:', sp.expand(Tc - pred) == 0)
