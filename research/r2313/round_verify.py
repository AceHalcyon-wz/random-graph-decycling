# -*- coding: utf-8 -*-
"""Round verification: (1) T_c=(a+c)(b+c)-ne; (2) top shell; (3) random T_c>=0, D>=0."""
import itertools, random, sympy as sp, sys
from deficit_struct import classes, named
t=sp.symbols('t')

def coefs(P):
    P=sp.expand(P)
    if P==0: return [0]
    return sp.Poly(P,t).all_coeffs()[::-1]

def nonneg(P):
    return all(c>=0 for c in coefs(P))

print('=== named: identity + top shell ===')
for name,(H,nv) in named().items():
    c=classes(H,nv)
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    A=a+cc; B=b+cc
    T1=sp.expand(A*B-n*e)
    Z=sp.expand(n+a+b+cc+e)
    T0=sp.expand((n+b+cc)*(n+a+cc)-n*Z)
    d=sp.Poly(cc,t).degree() if cc!=0 else -1
    top=[0]*100
    Tc=sp.Poly(T1,t)
    lead_c=int(sp.Poly(cc,t).all_coeffs()[0]) if cc!=0 else 0
    ok_top = (d<0) or (Tc.degree()==2*d and int(Tc.all_coeffs()[0])==lead_c**2)
    print(name,'T1==T0',sp.expand(T1-T0)==0,'T>=0',nonneg(T1),'topdeg',d,'topshell',ok_top)

print('=== random: T_c>=0 and D>=0 ===')
random.seed(20261106)
badT=0; badD=0; badtop=0; tot=0
for trial in range(60):
    nv=random.randint(5,8)
    allp=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    m=random.randint(nv-1,min(len(allp),15))
    H=random.sample(allp,m)
    c=classes(H,nv)
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    Z=sp.expand(n+a+b+cc+e)
    Tc=sp.expand((n+b+cc)*(n+a+cc)-n*Z)
    D=sp.expand(n*e-a*b-a*cc-b*cc)
    tot+=1
    if not nonneg(Tc):
        badT+=1; print(' T NEG',nv,H)
    if not nonneg(D):
        badD+=1; print(' D NEG',nv,H,sp.factor(D))
print('graphs',tot,'T_c<0',badT,'D<0',badD)
