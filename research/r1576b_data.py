
# -*- coding: utf-8 -*-
import sympy as sp
import random, itertools
x,y=sp.symbols('x y')
def lab_of(n,edges,mask):
    p=list(range(n))
    def f(a):
        while p[a]!=a: p[a]=p[p[a]]; a=p[a]
        return a
    for k,(u,v) in enumerate(edges):
        if mask>>k&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    roots={}; out=[]
    for v in range(n):
        r=f(v)
        if r not in roots: roots[r]=len(roots)
        out.append(roots[r])
    return out,len(set(out))
def term_of(lab,terms):
    t=[lab[q] for q in terms]
    if t[0]==t[1]==t[2]: return 0
    if t[0]==t[1]: return 1
    if t[0]==t[2]: return 2
    if t[1]==t[2]: return 3
    return 4
SGN={(4,0):1,(3,1):-1,(3,2):-1,(1,2):-1}
TYS=['I','T1','T2','P','S']
def S_of(n,edges,terms):
    m=len(edges); full=(1<<m)-1; out={}
    for mask in range(1<<m):
        la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,full^mask)
        s=SGN.get((term_of(la,terms),term_of(lb,terms)),0)
        if s==0: continue
        out[(cA,cB)]=out.get((cA,cB),0)+s
    poly=sp.Integer(0)
    for (dA,dB),c in out.items():
        if c: poly+=c*x**dA*y**dB
    return sp.expand(poly),out
random.seed(7)
def H_of(poly,n,M):
    pol=sp.Poly(poly,x,y)
    return sp.expand(sum(c*x**mm[0]*y**mm[1] for mm,c in pol.terms() if sum(mm)==M))
graphs=[([(0,4),(2,4),(0,3),(2,3),(1,2),(3,4)],(0,1,2)),
        ([(0,1),(0,2),(0,3),(0,4),(1,2),(3,4)],(0,1,2)),
        ([(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)],(0,1,2)),
        ([(0,1),(1,3),(2,4),(3,4),(0,2),(1,4),(2,3)],(0,1,2))]
for E,terms in graphs:
    n=5; m=len(E); M=2*n-m
    S,out=S_of(n,E,terms)
    H=H_of(S,n,M)
    print('--- graph',E,'m',m,'M',M)
    print('   S =',sp.factor(S))
    print('   H_M(deg',M,') =',sp.factor(H),'  H(1,1)=',H.subs({x:1,y:1}))
