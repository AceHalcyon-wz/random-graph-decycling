# -*- coding: utf-8 -*-
"""Test candidate product inequalities among H_0,H_1 class counts that could dominate C's negatives."""
import random, sympy as sp
import sys
sys.path.insert(0,'research/r2313')
from general_dc import classes_marks, delete, contract
t=sp.symbols('t')
def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    return 1 if all(c>=0 for c in sp.Poly(P,t).all_coeffs()) else -1
def vec(c):
    return c['n'],c['a'],c['b'],c['c'],c['e']
cands={
 'c0n1 - n0e1': lambda v0,v1: v0[3]*v1[0]-v0[0]*v1[4],
 'c0n1 - e0n1': lambda v0,v1: (v0[3]-v0[4])*v1[0],
 'n0c1 - n0e1': lambda v0,v1: v0[0]*(v1[3]-v1[4]),
 'c0n1+n0c1 - n0e1-e0n1': lambda v0,v1: v0[3]*v1[0]+v0[0]*v1[3]-v0[0]*v1[4]-v0[4]*v1[0],
 'a0b1+b0a1 - n0e1': lambda v0,v1: v0[1]*v1[2]+v0[2]*v1[1]-v0[0]*v1[4],
 'a0c1+b0c1 - e0n1': lambda v0,v1: (v0[1]+v0[2])*v1[3]-v0[4]*v1[0],
 'c0(a1+b1) - n0e1': lambda v0,v1: v0[3]*(v1[1]+v1[2])-v0[0]*v1[4],
 'e0n1 - n0e1': lambda v0,v1: v0[4]*v1[0]-v0[0]*v1[4],
}
def check(H,nv,marks,h,v0=None,v1=None):
    if v0 is None:
        H0=delete(H,h); H1,n1,idx=contract(H,nv,h)
        marks1=tuple(idx[m] if m!=H[h][1] else idx[H[h][0]] for m in marks)
        v0=vec(classes_marks(H0,nv,marks)); v1=vec(classes_marks(H1,n1,marks1))
    out={}
    for name,f in cands.items():
        out[name]=signP(f(v0,v1))
    return out
from deficit_struct import named
import time
random.seed(31337)
fail={k:0 for k in cands}; tot=0
for name in ('K4','K5','C6','W4','K33'):
    H,nv=named()[name]
    for h in range(len(H)):
        o=check(H,nv,(0,1,2),h); tot+=1
        for k,s in o.items():
            if s<0: fail[k]+=1
print('named edges',tot); [print(' ',k,'neg',v) for k,v in fail.items()]
fail={k:0 for k in cands}; tot=0
for trial in range(120):
    n=random.randint(5,7); allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=random.randint(n-1,min(len(allp),9))
    H=random.sample(allp,m); marks=tuple(random.randrange(n) for _ in range(3))
    for h in range(len(H)):
        o=check(H,n,marks,h); tot+=1
        for k,s in o.items():
            if s<0: fail[k]+=1
print('random edges',tot); [print(' ',k,'neg',v) for k,v in fail.items()]
