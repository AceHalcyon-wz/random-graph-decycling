# -*- coding: utf-8 -*-
"""R2166-A witness: two triangles sharing v; H = edge uw + triangle(v,a,b).
Terminals (u,v,w); v is a cut vertex but does NOT separate u,w.
Claimed: T_c(H) = t(1+t)(1+3t+3t^2)^2 (leading shell t^6 = 2n-4 with n=5).
Also: the separating case (w isolated from u) gives T_c = 0.
"""
import sys
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp, tc_from_classes

t = sp.symbols('t')
# vertices: 0=u, 1=v, 2=w, 3=a, 4=b
E = [(0, 2), (1, 3), (1, 4), (3, 4)]
n = 5
tr = (0, 1, 2)
Z, C = classes(n, E, *tr)
Tc = sp.expand(tc_from_classes(C, t))
Zt = 1 + 3 * t + 3 * t ** 2
pred = sp.expand(t * (1 + t) * Zt ** 2)
print('classes:', {k: C[k] for k in C})
print('Tc =', Tc)
print('pred =', pred)
print('equal:', sp.expand(Tc - pred) == 0)
print('leading coeff (t^6):', sp.Poly(Tc, t).all_coeffs()[0])
# category counts
print('n field count:', zp(C['1'], t), ' c:', zp(C['uw'], t), ' e:', zp(C['5'], t))
# separating case: terminals (u,v,w') with w' in the triangle-side, u isolated from v
# take H = triangle(v,a,b)+edge(u,w) but terminals (0,1,3): v separates u from a
Z2, C2 = classes(n, E, 0, 1, 3)
Tc2 = sp.expand(tc_from_classes(C2, t))
print('separating (0,1,3): Tc =', Tc2)
