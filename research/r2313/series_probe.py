# -*- coding: utf-8 -*-
"""Series (degree-2 nonterminal) reduction identity and cross-term sign."""
import random, sympy as sp
from fastclass import fast_classes
t=sp.symbols('t')
def Tc(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand((n+b+cc)*(n+a+cc)-n*(n+a+b+cc+e))
def sub(a,b):
    return {k:sp.expand(a[k]-b[k]) for k in 'nabce'}
def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    return 1 if all(c>=0 for c in sp.Poly(P,t).all_coeffs()) else -1

random.seed(99)
ident=0; idfail=0; crossbad=0; tested=0
for trial in range(80):
    nv=random.randint(4,7)
    allp=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    m=random.randint(nv-1,min(len(allp),nv+4))
    H=random.sample(allp,m)
    deg={v:0 for v in range(nv)}
    for (i,j) in H: deg[i]+=1; deg[j]+=1
    cand=[x for x in range(3,nv) if deg[x]==2]
    if not cand: continue
    x=cand[0]
    nbrs=[j if i==x else i for (i,j) in H if i==x or j==x]
    y,z=nbrs[0],nbrs[1]
    keep=[v for v in range(nv) if v!=x]; idx={v:k for k,v in enumerate(keep)}
    H1=[(idx[i],idx[j]) for (i,j) in H if i!=x and j!=x]
    H2=H1+[(idx[y],idx[z])]
    cH=fast_classes(H,nv); c1=fast_classes(H1,nv-1); c2=fast_classes(H2,nv-1)
    ok=all(sp.expand(cH[k]-((1+t)*c1[k]+t*c2[k]))==0 for k in 'nabce')
    tested+=1
    if not ok:
        idfail+=1
        if idfail<=2:
            print('IDENT FAIL',nv,H,'x',x,'yz',y,z)
            for k in 'nabce': print('  ',k,sp.expand(cH[k]-((1+t)*c1[k]+t*c2[k])))
        continue
    ident+=1
    # cross term B = (Tc(H) - (1+t)^2 Tc(H1) - t^2 Tc(H2)) / (2t(1+t))
    T=sp.expand(Tc(cH) - (1+t)**2*Tc(c1) - t**2*Tc(c2))
    # T should equal 2t(1+t)*B; test divisibility and sign of quotient
    B=sp.simplify(T/(2*t*(1+t)))
    Bp=sp.expand(B)
    s=signP(Bp)
    if s<0:
        crossbad+=1
        if crossbad<=3: print('CROSS NEG',nv,H,'x',x,'yz',y,z,'B',sp.factor(Bp)[:120])
print('tested',tested,'identity ok',ident,'idfail',idfail,'cross-neg',crossbad)
