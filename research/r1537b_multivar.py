# -*- coding: utf-8 -*-
"""R1537-B: is R(H) a multivariate polynomial in edge weights w_e with ALL nonneg coefficients?
If yes -> R>=0 for all H and all weights, no induction needed.
Enumerate forests with per-edge symbolic weights."""
import itertools, sympy as sp, random

TERMS=(0,1,2,3)

def canon(comp, terms):
    mp={}; out=[]
    for t in terms:
        c=comp[t]
        if c not in mp: mp[c]=len(mp)
        out.append(mp[c])
    return tuple(out)

def R_multivar(n, E):
    m=len(E); W=sp.symbols('w0:%d'%m)
    Zpi={}
    for mask in range(1<<m):
        p=list(range(n))
        def find(x):
            while p[x]!=x:
                p[x]=p[p[x]]; x=p[x]
            return x
        ok=True; w=sp.Integer(1); k=0
        for i in range(m):
            if mask>>i&1:
                a,b=E[i]; ra,rb=find(a),find(b)
                if ra==rb: ok=False; break
                p[ra]=rb; w*=W[i]; k+=1
        if not ok: continue
        comp=[find(x) for x in range(n)]
        part=canon(comp,TERMS)
        Zpi[part]=Zpi.get(part,0)+w
    def S(pred): return sp.expand(sum(v for k,v in Zpi.items() if pred(k)))
    Z=S(lambda k: True)
    ZnotX=S(lambda k: k[0]!=k[1])
    ZnotY=S(lambda k: k[2]!=k[3])
    ZBAD=S(lambda k: k[0]!=k[1] and k[2]!=k[3] and not(k[0]==k[2] and k[1]==k[3]) and not(k[0]==k[3] and k[1]==k[2]))
    ZD1=S(lambda k: k[0]==k[2] and k[1]==k[3] and k[0]!=k[1])
    ZD2=S(lambda k: k[0]==k[3] and k[1]==k[2] and k[0]!=k[1])
    X=sp.expand(ZD1-ZD2)
    N=sp.expand(ZnotX*ZnotY-Z*ZBAD)
    R=sp.expand(N-X*X)
    if R==0: return R, W, None
    poly=sp.Poly(R,*W)
    neg=[(mon,c) for mon,c in poly.terms() if c<0]
    return R, W, neg

tests=[]
# small graphs: n=5 with 4 terminals 0..3 and vertex 4
E1=[(0,1),(0,4),(1,4),(2,3),(2,4),(3,4)]
E2=[(0,2),(1,3),(0,4),(1,4),(2,4),(3,4)]
E3=[(0,4),(1,4),(2,4),(3,4),(0,1),(2,3),(0,2)]
E4=[(0,4),(1,4),(2,4),(3,4),(0,2),(1,3),(4,4)][:6]
tests=[('E1',5,E1),('E2',5,E2),('E3',5,E3)]
for name,n,E in tests:
    R,W,neg=R_multivar(n,E)
    print(name,'n',n,'E',E)
    print('  R=',R)
    print('  neg coeffs:', None if neg is None else neg[:6], 'count', 0 if neg is None else len(neg))
