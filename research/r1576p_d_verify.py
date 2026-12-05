# -*- coding: utf-8 -*-
# R1576p-D: verify the type-reduced identity  Delta = sum_{types} C(a,k;a',k')*N  (C=[z^4]P)
# and record the layer breakdown.  Uses C table from r1576p_c_type.py (same file computes both).
import json, random
from fractions import Fraction as F
import sympy as sp
Z=sp.Symbol('z')
def partitions_of(n):
    res=[]
    def rec(i,cur,mx):
        if i==n: res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return res
def nblocks(pi): return len(set(pi))
def mobius(pi,tau):
    for i in range(len(pi)):
        for j in range(len(pi)):
            if pi[i]==pi[j] and tau[i]!=tau[j]: return 0
    bs={}
    for i,b in enumerate(tau): bs.setdefault(b,[]).append(i)
    val=1
    for b,vs in bs.items():
        k=len({pi[v] for v in vs}); f=1
        for t in range(2,k): f*=t
        val*=((-1)**(k-1))*f
    return val
def join3(a,b):
    p=list(range(3))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    for P in (a,b):
        for i in range(3):
            for j in range(3):
                if P[i]==P[j]:
                    x,y=f(i),f(j)
                    if x!=y: p[x]=y
    m={}; out=[]
    for i in range(3):
        r=f(i)
        if r not in m: m[r]=len(m)
        out.append(m[r])
    return tuple(out)
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
NAMES=['I','T1','T2','P','S']
SGN={(4,0):1,(3,1):-1,(3,2):-1,(1,2):-1}
K=[[sum(s*mobius(TP[a],TP[rho])*mobius(TP[b],TP[sig]) for (a,b),s in SGN.items()) for sig in range(5)] for rho in range(5)]
M=[[K[r][c]+K[c][r] for c in range(5)] for r in range(5)]
def slev(a,rho):
    j=join3(TP[a],TP[rho]); return len(set(TP[a]))-len(set(j))+1
def h(s,k):
    v=((-1)**(s-1))*sp.factorial(s-1)*Z
    for m in range(s,k): v*=(Z-m)
    return sp.expand(v)
def falling(k):
    v=sp.Integer(1)
    for m in range(k): v*=(Z-m)
    return sp.expand(v)
def wvec(a): return [sp.cancel(h(slev(a,r),9)/h(1,9)) for r in range(5)]
Gt=[[sp.cancel(sum(wvec(a)[r]*sp.Rational(M[r][c],2)*wvec(b)[c] for r in range(5) for c in range(5))) for b in range(5)] for a in range(5)]
def Pmix(a,k,b,k2):
    P=sp.cancel(sp.Rational(1,2)*falling(k)*falling(k2)*Gt[a][b])
    num,den=sp.fraction(sp.together(P)); den=sp.expand(den)
    assert den.is_number and den!=0
    return sp.Poly(sp.expand(num),Z),den
KMAX=7; C={}
for a in range(5):
    for b in range(5):
        if Gt[a][b]==0: continue
        for k in range(nblocks(TP[a]),KMAX+1):
            for k2 in range(nblocks(TP[b]),KMAX+1):
                P,den=Pmix(a,k,b,k2)
                c4=P.coeff_monomial(Z**4) if P.degree()>=4 else 0
                if c4!=0: C[(a,k,b,k2)]=F(int(c4))/F(int(den))
json.dump({str((NAMES[a],k,NAMES[b],k2)):str(v) for (a,k,b,k2),v in C.items()},open('research/r1576p_c_Ctable.json','w'),indent=1)
print("C entries:",len(C))

def pt(pi,terms):
    t=[pi[q] for q in terms]; m={}; out=[]
    for a in t:
        if a not in m: m[a]=len(m)
        out.append(m[a])
    return tuple(out)
def lab_of(n,edges,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            a,b=f(u),f(v)
            if a!=b: par[a]=b
    lab={}; out=[]
    for v in range(n):
        r=f(v)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out),len(lab)
def redsum(n,edges,terms):
    P_=partitions_of(n)
    ty=[TP.index(pt(pi,terms)) for pi in P_]; kk=[nblocks(pi) for pi in P_]
    tot={}
    for i,pi in enumerate(P_):
        ein=[pi[u]==pi[v] for (u,v) in edges]
        for j,sg in enumerate(P_):
            ok=True; f=1
            for t,(u,v) in enumerate(edges):
                b=(sg[u]==sg[v])
                if ein[t] and b: f*=2
                elif ein[t] or b: pass
                else: ok=False; break
            if not ok: continue
            key=(ty[i],kk[i],ty[j],kk[j])
            tot[key]=tot.get(key,0)+f
    s4=F(0); lay={}; bypair={}
    for key,N in tot.items():
        if key in C:
            v=C[key]*N; s4+=v
            lay[(key[1],key[3])]=lay.get((key[1],key[3]),0)+v
            bypair[key]=v
    return s4,lay,tot,bypair
random.seed(20251023)
terms=(0,1,2)
allok=True
for n in (5,6,7):
    m=2*n-4
    for trial in range(3):
        edges=[]
        while len(edges)<m:
            u=random.randrange(n); v=random.randrange(n)
            if u!=v and tuple(sorted((u,v))) not in [tuple(sorted(e)) for e in edges]:
                edges.append((u,v))
        s4,lay,tot,bypair=redsum(n,edges,terms)
        d=0
        for mask in range(1<<m):
            la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,((1<<m)-1)^mask)
            key=(TP.index(pt(la,terms)),TP.index(pt(lb,terms)))
            if key in SGN: d+=SGN[key]
        ok=(s4==d); allok=allok and ok
        print("n=%d m=%d Delta_direct=%d  sumC*N=%s  match=%s"%(n,m,d,s4,ok))
        nz={k:str(v) for k,v in sorted(lay.items()) if v!=0}
        print("   layer(k,k') partials:",nz)
        if n==5 and trial==0:
            print("   per-type-pair contributions (nonzero):")
            for key in sorted(bypair,key=lambda t:(t[1]+t[3],t)):
                print("      %-2s k=%d | %-2s k=%d  N=%d  C=%s  term=%s"%(NAMES[key[0]],key[1],NAMES[key[2]],key[3],tot[key],C[key],bypair[key]))
print("ALL MATCH:",allok)
