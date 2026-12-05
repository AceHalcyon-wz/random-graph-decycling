# -*- coding: utf-8 -*-
"""Test the two one-sided cross inequalities X0Y1>=N0Z1 and X1Y0>=N1Z0."""
import random, sympy as sp
from fastclass import fast_classes
t=sp.symbols('t')

def delete(H,h): return [e for k,e in enumerate(H) if k!=h]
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
    return 1 if all(c>=0 for c in sp.Poly(P,t).all_coeffs()) else -1

def check(H,nv):
    r1=[];r2=[];tests=0
    for h,(i,j) in enumerate(H):
        if i<3 or j<3: continue
        H0=delete(H,h); H1,n1=contract(H,nv,h)
        X0,Y0,N0,Z0=vec(fast_classes(H0,nv)); X1,Y1,N1,Z1=vec(fast_classes(H1,n1))
        C1=sp.expand(X0*Y1-N0*Z1); C2=sp.expand(X1*Y0-N1*Z0)
        tests+=1
        if signP(C1)<0: r1.append((h,sp.factor(C1)))
        if signP(C2)<0: r2.append((h,sp.factor(C2)))
    return tests,r1,r2

from fastclass import fast_classes
from deficit_struct import named
print('--- named ---')
for name,(H,nv) in named().items():
    tt,r1,r2=check(H,nv)
    print(name,'tests',tt,'C1neg',len(r1),'C2neg',len(r2))
    for h,f in (r1+r2)[:3]: print('   ',h,str(f)[:150])

print('--- random ---')
random.seed(7)
tot=0; bad1=0; bad2=0; ex=[]
for _ in range(80):
    n=random.randint(5,7); allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=random.randint(n-1,min(len(allp),n+4))
    H=random.sample(allp,m)
    tt,r1,r2=check(H,n)
    tot+=tt; bad1+=len(r1); bad2+=len(r2)
    if (r1 or r2) and len(ex)<6: ex.append((n,H,r1[:2],r2[:2]))
print('edges',tot,'C1 bad',bad1,'C2 bad',bad2)
for n,H,r1,r2 in ex:
    print('FAIL n',n,H)
    for h,f in r1: print('  C1 e',h,str(f)[:150])
    for h,f in r2: print('  C2 e',h,str(f)[:150])
