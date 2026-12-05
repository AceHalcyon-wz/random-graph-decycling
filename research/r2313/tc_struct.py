# -*- coding: utf-8 -*-
"""T_c structure: check T_c = Z_AZ_B-nZ = c^2+cn-D; test stronger NA bound Z_AZ_B-(n+c)Z."""
import sympy as sp
from deficit_struct import classes, named, find
t=sp.symbols('t')

def poly_sign(P):
    P=sp.expand(P)
    if P==0: return 'zero'
    return sp.Poly(P,t).all_coeffs() and ('nonneg' if all(c>=0 for c in sp.Poly(P,t).all_coeffs()) else 'HASNEG')

for name,(H,nv) in named().items():
    c=classes(H,nv)
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    Z=sp.expand(n+a+b+cc+e)
    Tc=sp.expand((n+b+cc)*(n+a+cc)-n*Z)
    chk=sp.expand(Tc-(cc**2+cc*n-(n*e-a*b-a*cc-b*cc)))
    NA=sp.expand((n+b+cc)*(n+a+cc)-(n+cc)*Z)   # stronger: 2-event negative association
    print(name)
    print('  T_c ident check:',chk==0, ' T_c sign:',poly_sign(Tc),' T_c:',sp.factor(Tc))
    print('  NA bound sign:',poly_sign(NA), ' NA:',sp.factor(NA))
