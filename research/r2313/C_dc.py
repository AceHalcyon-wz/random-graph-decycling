# -*- coding: utf-8 -*-
"""Test the D-C recursion for C_h: C_h(H)=C_h(H-g)+t^2 C_h(H/g)+t*D, sign of D."""
import random, sympy as sp
from general_dc import classes_marks, delete, contract
t=sp.symbols('t')
def vec(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand(n+b+cc), sp.expand(n+a+cc), n, sp.expand(n+a+b+cc+e)
def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    return 1 if all(q>=0 for q in sp.Poly(P,t).all_coeffs()) else -1
def Cval(H,nv,marks,h):
    H0=delete(H,h); H1,n1,idx=contract(H,nv,h)
    marks1=tuple(idx[m] if m!=H[h][1] else idx[H[h][0]] for m in marks)
    X0,Y0,N0,Z0=vec(classes_marks(H0,nv,marks)); X1,Y1,N1,Z1=vec(classes_marks(H1,n1,marks1))
    return sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)
random.seed(2027)
bad=0; tested=0; ex=[]
for trial in range(60):
    nv=random.randint(5,7)
    allp=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    m=random.randint(nv,min(len(allp),nv+4))
    H=random.sample(allp,m); marks=(0,1,2)
    nonterm=[k for k,(i,j) in enumerate(H) if i>=3 and j>=3]
    if len(nonterm)<2: continue
    h,g=nonterm[0],nonterm[1]
    H0=delete(H,g); H1,n1,idx=contract(H,nv,g)
    # C_h on H, H-g, H/g (need h index mapping in each)
    def C_h_in(Hx,nx,hx):
        i,j=Hx[hx]
        if i<3 or j<3: return None
        return Cval(Hx,nx,marks,hx)
    Ch=C_h_in(H,nv,h)
    # map h into H-g
    h0 = h if h<g else h-1
    if h0>=len(H0): continue
    C0=C_h_in(H0,nv,h0)
    # map h into H/g: edge h survives unless it is g; endpoints mapped
    h1 = h if h<g else h-1
    if h1>=len(H1): continue
    C1=C_h_in(H1,n1,h1)
    if Ch is None or C0 is None or C1 is None: continue
    D=sp.expand((Ch-C0-t*t*C1)/t) if sp.expand(Ch-C0-t*t*C1)!=0 else sp.Integer(0)
    tested+=1
    if signP(D)<0:
        bad+=1
        if len(ex)<4: ex.append((nv,H,h,g,sp.factor(D)[:150]))
print('tested',tested,'D negative',bad)
for e in ex: print(e)
