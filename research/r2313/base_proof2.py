# -*- coding: utf-8 -*-
"""Verify bracket identity with rational simplification and the per-claw bound."""
import random, sympy as sp
from fastclass import fast_classes
t=sp.symbols('t')
def Tc(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))
def bracket(H,nv):
    fac=[]
    for (p,q) in [(0,1),(1,2),(0,2)]:
        m=sum(1 for (i,j) in H if {i,j}=={p,q})
        al=sp.Integer(m)*t if {p,q}=={0,1} else sp.Integer(0)
        be=sp.Integer(m)*t if {p,q}=={1,2} else sp.Integer(0)
        ga=sp.Integer(m)*t if {p,q}=={0,2} else sp.Integer(0)
        fac.append([sp.Integer(1),al,be,ga,sp.Integer(0)])
    for x in range(3,nv):
        mu=sum(1 for (i,j) in H if {i,j}=={x,0}); mv=sum(1 for (i,j) in H if {i,j}=={x,1}); mw=sum(1 for (i,j) in H if {i,j}=={x,2})
        fac.append([1+(mu+mv+mw)*t, mu*mv*t*t, mv*mw*t*t, mu*mw*t*t, mu*mv*mw*t**3])
    G=sp.Integer(1)
    for f in fac: G=sp.expand(G*f[0])
    C=sum(f[3]/f[0] for f in fac)
    Wg=sum((f[1]*f[2]+f[1]*f[3]+f[2]*f[3])/f[0]**2 for f in fac)
    Eg=sum(f[4]/f[0] for f in fac)
    return sp.together(G**2*(C*C+C+Wg-Eg)),fac
random.seed(99)
bad=0; tested=0
for trial in range(40):
    nv=random.randint(3,7); H=[]
    for (p,q) in [(0,1),(1,2),(0,2)]:
        for _ in range(random.randint(0,2)): H.append((p,q))
    for x in range(3,nv):
        for tm in (0,1,2):
            for _ in range(random.randint(0,2)):
                if random.random()<0.5: H.append((x,tm))
    H=[e for e in H if e[0]<3 or e[1]<3]
    if not H: continue
    T=Tc(fast_classes(H,nv)); rhs,fac=bracket(H,nv)
    tested+=1
    if sp.simplify(T-rhs)!=0:
        bad+=1
        if bad<=2: print('BRACKET FAIL',nv,H,sp.factor(sp.simplify(T-rhs))[:100])
print('bracket tested',tested,'mismatch',bad)
# verify the per-claw lower bound symbolically for general multiplicities
mu,mv,mw=sp.symbols('mu mv mw',positive=True)
g=1+(mu+mv+mw)*t
bound=mu*mw*t**2*(1+mu*t)*(1+mw*t)/g**2
expr=sp.simplify((mu*mv*t**2)*(mv+mw+mu)*t**2 + (mu*mw*t**2)**2 + mu*mw*t**2*g - mu*mv*mw*t**3*g - bound*g**2)
print('per-claw bound residual:',sp.simplify(expr))
