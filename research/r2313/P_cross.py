# -*- coding: utf-8 -*-
"""Test the P-projected cross term B(Pv0,Pv1) >= 0 and the product inequality e(2n+a+b+2c+e) <= F."""
import random, sympy as sp
from general_dc import classes_marks, delete, contract
t=sp.symbols('t')
def vec(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    X=sp.expand(n+b+cc); Y=sp.expand(n+a+cc); Z=sp.expand(n+a+b+cc+e)
    return X,Y,n,Z,cc,e
def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    return 1 if all(q>=0 for q in sp.Poly(P,t).all_coeffs()) else -1
def test(H,nv,marks):
    out={'BP':0,'prod':0}; tot=0
    for h in range(len(H)):
        H0=delete(H,h); H1,n1,idx=contract(H,nv,h)
        marks1=tuple(idx[m] if m!=H[h][1] else idx[H[h][0]] for m in marks)
        X0,Y0,N0,Z0,c0,e0=vec(classes_marks(H0,nv,marks))
        X1,Y1,N1,Z1,c1,e1=vec(classes_marks(H1,n1,marks1))
        # P-projected: X->X+e, Y->Y+e, N,Z same
        XP0=sp.expand(X0+e0); YP0=sp.expand(Y0+e0)
        XP1=sp.expand(X1+e1); YP1=sp.expand(Y1+e1)
        BP=sp.expand(XP0*YP1+XP1*YP0-N0*Z1-N1*Z0)
        if signP(BP)<0: out['BP']+=1
        # F(H) = Q(Pv) = XP*YP - N*Z? careful: Q=XY-NZ, so F=XP*YP-N*Z
        F0=sp.expand(XP0*YP0-N0*Z0); F1=sp.expand(XP1*YP1-N1*Z1)
        # product inequality for H: e*(2n+a+b+2c+e) <= F0 + t^2 F1 + t BP
        F=sp.expand(F0+t**2*F1+t*BP)
        # need the class vector of H: reconstruct via vec on H directly
        XH,YH,NH,ZH,cH,eH=vec(classes_marks(H,nv,marks))
        lhs=sp.expand(eH*(2*NH+ (XH-YH+NH) + (YH-XH+NH) + 2*cH + eH)) # a = Y-n-c, b=X-n-c
        # safer: a=Y-n-cH, b=X-n-cH
        aH=sp.expand(YH-NH-cH); bH=sp.expand(XH-NH-cH)
        lhs=sp.expand(eH*(2*NH+aH+bH+2*cH+eH))
        if signP(sp.expand(F-lhs))<0: out['prod']+=1
        tot+=1
    return tot,out
from deficit_struct import named
for name in ('K4','K5','C6','W4','K33'):
    H,nv=named()[name]
    tot,o=test(H,nv,(0,1,2))
    print(name,'edges',tot,'BPneg',o['BP'],'prodneg',o['prod'])
random.seed(5150)
tot=0; agg={'BP':0,'prod':0}
for _ in range(80):
    n=random.randint(5,7); allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=random.randint(n-1,min(len(allp),n+3))
    H=random.sample(allp,m); marks=tuple(random.randrange(n) for _ in range(3))
    tt,o=test(H,n,marks); tot+=tt
    for k in agg: agg[k]+=o[k]
print('random edges',tot,agg)
