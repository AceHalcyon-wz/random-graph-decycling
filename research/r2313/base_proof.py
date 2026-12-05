# -*- coding: utf-8 -*-
"""Verify the bracket formula for the base family (multigraphs) and its positivity."""
import random, sympy as sp
from fastclass import fast_classes
t=sp.symbols('t')
u,v,w=0,1,2

def Tc(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))

def bracket(H,nv):
    # factors with multiplicities
    fac=[]
    def add(g,al,be,ga,ep):
        fac.append([sp.expand(g),sp.expand(al),sp.expand(be),sp.expand(ga),sp.expand(ep)])
    for (p,q) in [(u,v),(v,w),(u,w)]:
        m=sum(1 for (i,j) in H if {i,j}=={p,q})
        al=sp.Integer(m)*t if {p,q}=={u,v} else sp.Integer(0)
        be=sp.Integer(m)*t if {p,q}=={v,w} else sp.Integer(0)
        ga=sp.Integer(m)*t if {p,q}=={u,w} else sp.Integer(0)
        add(1,al,be,ga,0)
    for x in range(nv):
        if x<3: continue
        mu=sum(1 for (i,j) in H if {i,j}=={x,u})
        mv=sum(1 for (i,j) in H if {i,j}=={x,v})
        mw=sum(1 for (i,j) in H if {i,j}=={x,w})
        g=1+(mu+mv+mw)*t
        add(g, mu*mv*t*t, mv*mw*t*t, mu*mw*t*t, mu*mv*mw*t**3)
    G=sp.Integer(1)
    for f in fac: G=sp.expand(G*f[0])
    C=sp.Integer(0); Wg=sp.Integer(0); Eg=sp.Integer(0)
    for f in fac:
        g,al,be,ga,ep=f
        C=sp.expand(C+ga/g)
        Wg=sp.expand(Wg+(al*be+al*ga+be*ga)/g**2)
        Eg=sp.expand(Eg+ep/g)
    return G,C,Wg,Eg,fac

def check(H,nv):
    c=fast_classes(H,nv); T=Tc(c)
    G,C,Wg,Eg,fac=bracket(H,nv)
    rhs=sp.expand(G**2*(C*C+C+Wg-Eg))
    return sp.expand(T-rhs)==0, T

random.seed(2026)
bad=0; tested=0
for trial in range(80):
    nv=random.randint(3,7); H=[]
    # terminal bundles with multiplicities 0..2
    for (p,q) in [(0,1),(1,2),(0,2)]:
        for _ in range(random.randint(0,2)): H.append((p,q))
    for x in range(3,nv):
        for tm in (0,1,2):
            for _ in range(random.randint(0,2)): 
                if random.random()<0.5: H.append((x,tm))
    # ensure base
    H=[e for e in H if e[0]<3 or e[1]<3]
    ok,T=check(H,nv); tested+=1
    if not ok:
        bad+=1
        if bad<=3: print('FORMULA FAIL',nv,H)
    # positivity
    fac=sp.Poly(T,t)
    if not all(q>=0 for q in fac.all_coeffs()):
        print('T NEG',nv,H,sp.factor(T)); break
print('tested',tested,'formula mismatches',bad)
# verify the claw bound on random factor sets
badb=0
for trial in range(20000):
    k=random.randint(1,4)
    # random claw factors and other factors, check bracket >= 0 numerically at random t
    tv=random.choice([0.1,0.5,1.0,2.0,5.0])
    fac=[]
    for _ in range(k):
        mu,mv,mw=[random.randint(1,3) for _ in range(3)]
        fac.append((1+(mu+mv+mw)*tv, mu*mv*tv*tv, mv*mw*tv*tv, mu*mw*tv*tv, mu*mv*mw*tv**3))
    C=sum(f[3]/f[0] for f in fac)
    Wg=sum((f[1]*f[2]+f[1]*f[3]+f[2]*f[3])/f[0]**2 for f in fac)
    Eg=sum(f[4]/f[0] for f in fac)
    if C*C+C+Wg-Eg < -1e-12: badb+=1
print('claw-only numeric bracket negative:',badb,'/20000')
