# -*- coding: utf-8 -*-
import sys
sys.path.insert(0, '.')
from r2141_quotient import poly, ident_map, delta_five, padd, pmul

n, E, u, v, w = 3, [(0, 1), (0, 2)], 1, 0, 2
P0 = poly(n, E)
P1 = poly(n, E, ident_map(n, [(u, v)]))
P2 = poly(n, E, ident_map(n, [(v, w)]))
P3 = poly(n, E, ident_map(n, [(u, v), (v, w)]))
print('P0', P0)
print('P1', P1, ident_map(n, [(u, v)]))
print('P2', P2, ident_map(n, [(v, w)]))
print('P3', P3, ident_map(n, [(u, v), (v, w)]))
print('rhs', delta_five(n, E, u, v, w))
lhs = padd(pmul(P1, P2), pmul(P3, P0), -1)
print('lhs', lhs)
