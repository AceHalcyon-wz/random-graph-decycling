# -*- coding: utf-8 -*-
"""Correct D-C cross term for T_c = Z_A Z_B - n Z (all five classes linear under D-C)."""
import random, sympy as sp, sys
from deficit_struct import classes
t=sp.symbols('t')

def delete(H,nv,h): return [e for k,e in enumerate(H) if k!=h], nv
def contract(H,nv,h):
    i,j=H[h]; keep=[v for v in range(nv) if v!=j]; idx={v:k for k,v in enumerate(keep)}
    E=[]
    for k,(x,y) in enumerate(H):
        if k==h: continue
        x=i if x==j else x; y=i if y==j else y
        if x==y: continue
        E.append((idx[x],idx[y]))
    return E,nv-1

def vec(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand(n+b+cc), sp.expand(n+a+cc), n, sp.expand(n+a+b+cc+e)

def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    co=sp.Poly(P,t).all_coeffs()
    return 1 if all(c>=0 for c in co) else -1

def cross(H,nv,h):
    H0,n0=delete(H,nv,h); H1,n1=contract(H,nv,h)
    X0,Y0,N0,Z0=vec(classes(H0,n0)); X1,Y1,N1,Z1=vec(classes(H1,n1))
    return sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)

def test(H,nv,verbose=False):
    bad=[]
    for h,(i,j) in enumerate(H):
        if i<3 or j<3: continue
        C=cross(H,nv,h)
        if signP(C)<0: bad.append((h,sp.factor(C)))
    return bad

from deficit_struct import named
print('--- named ---')
for name,(H,nv) in named().items():
    bad=test(H,nv)
    print(name,'bad',[(h,str(f)) for h,f in bad])

print('--- random ---')
random.seed(20261106)
fails=0; tot=0; ex=[]
for trial in range(200):
    n=random.randint(5,7)
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=random.randint(n-1,min(len(allp),n+3))
    E=random.sample(allp,m)
    bad=test(E,n)
    tot+=1
    if bad:
        fails+=1
        if len(ex)<6: ex.append((n,E,bad[:2]))
print('nonneg:',tot-fails,'/',tot)
for n,E,bad in ex:
    print(' FAIL n',n,'E',E)
    for h,f in bad: print('   e',h,str(f)[:200])
