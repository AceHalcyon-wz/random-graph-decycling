# -*- coding: utf-8 -*-
"""Larger generalized stress test of C>=0."""
import random, sympy as sp, time
from general_dc import classes_marks, delete, contract, vec
t=sp.symbols('t')
def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    return 1 if all(c>=0 for c in sp.Poly(P,t).all_coeffs()) else -1
def check(H,nv,marks):
    bad=[]; tested=0
    for h in range(len(H)):
        H0=delete(H,h); H1,n1,idx=contract(H,nv,h)
        marks1=tuple(idx[m] if m!=H[h][1] else idx[H[h][0]] for m in marks)
        X0,Y0,N0,Z0=vec(classes_marks(H0,nv,marks)); X1,Y1,N1,Z1=vec(classes_marks(H1,n1,marks1))
        C=sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)
        tested+=1
        if signP(C)<0: bad.append((h,sp.factor(C)))
    return tested,bad
random.seed(424242)
tot=0; fails=0; ex=[]; st=time.time()
N=140
for trial in range(N):
    n=random.randint(6,8)
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=random.randint(n-1,min(len(allp),12))
    H=random.sample(allp,m)
    marks=tuple(random.randrange(n) for _ in range(3))
    tt,bad=check(H,n,marks); tot+=tt
    if bad:
        fails+=1
        if len(ex)<8: ex.append((n,H,marks,bad[:2]))
    if trial%20==19:
        print('trial',trial+1,'edges',tot,'fails',fails,'%.0fs'%(time.time()-st))
print('DONE edges',tot,'fails',fails)
for n,H,marks,bad in ex:
    print('FAIL n',n,'marks',marks,'H',H)
    for h,f in bad: print('  h',h,str(f)[:160])
