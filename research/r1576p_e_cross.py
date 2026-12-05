# -*- coding: utf-8 -*-
# R1576p-E: cross-validation of the type-reduced kernel + universality test.
# (a) polynomial identity: sum_{pi,pi'} w(pi,pi') P(type,type'; z)  ==  sum_{rho,sig} K(rho,sig) W_{z,z}(rho,sig)
#     where the RHS is computed by the brute-force Mobius route (independent of the closed form).
# (b) is sum_pairs w *[z^4]P  identically zero for ARBITRARY weights w?  (universality test)
# Reuse note: Mobius/labelling conventions as in research/r1576a_graded.py; algebra from scratch.
import random, itertools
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
    if any(pi[i]==pi[j] and tau[i]!=tau[j] for i in range(len(pi)) for j in range(len(pi))): return 0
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
def slev(a,rho):
    j=join3(TP[a],TP[rho]); return len(set(TP[a]))-len(set(j))+1
def hs(s,k):
    v=((-1)**(s-1))*sp.factorial(s-1)*Z
    for m in range(s,k): v*=(Z-m)
    return sp.expand(v)
def falling(k):
    v=sp.Integer(1)
    for m in range(k): v*=(Z-m)
    return sp.expand(v)
def wvec(a): return [sp.cancel(hs(slev(a,r),9)/hs(1,9)) for r in range(5)]
Gt=[[sp.cancel(sum(wvec(a)[r]*sp.Rational(K[r][c]+K[c][r],2)*wvec(b)[c] for r in range(5) for c in range(5))) for b in range(5)] for a in range(5)]
def Ppoly(a,k,b,k2):
    return sp.expand(sp.Rational(1,2)*falling(k)*falling(k2)*Gt[a][b])
def pt(pi,terms):
    t=[pi[q] for q in terms]; m={}; out=[]
    for a in t:
        if a not in m: m[a]=len(m)
        out.append(m[a])
    return tuple(out)
terms=(0,1,2)
# ---------- (a) polynomial cross-check on small graphs ----------
def brute_W(n,edges):
    P_=partitions_of(n)
    g=[[None]*len(P_) for _ in TP]
    for ri in range(5):
        for i,pi in enumerate(P_):
            tot=sp.Integer(0)
            for tau in P_:
                mu=mobius(pi,tau)
                if mu==0: continue
                # tau|_T >= TP[ri]
                ok=all(TP[ri][x]==TP[ri][y] for x in range(3) for y in range(3) if tau[x]==tau[y])
                if not ok: continue
                tot+=mu*Z**nblocks(tau)
            g[ri][i]=sp.expand(tot)
    W=[[sp.Integer(0)]*5 for _ in range(5)]
    for ri in range(5):
        for si in range(5):
            tot=sp.Integer(0)
            for i,pi in enumerate(P_):
                if g[ri][i]==0: continue
                for j,sg in enumerate(P_):
                    if g[si][j]==0: continue
                    f=1; ok=True
                    for (u,v) in edges:
                        a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                        if a and b: f*=2
                        elif a or b: pass
                        else: ok=False; break
                    if ok: tot+=g[ri][i]*g[si][j]*f
            W[ri][si]=sp.expand(tot)
    T=sp.expand(sum(K[r][s]*W[r][s] for r in range(5) for s in range(5)))
    return T
def redpoly(n,edges):
    P_=partitions_of(n)
    ty=[TP.index(pt(pi,terms)) for pi in P_]; kk=[nblocks(pi) for pi in P_]
    tot=sp.Integer(0)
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
            tot+=f*Ppoly(ty[i],kk[i],ty[j],kk[j])
    return sp.expand(tot)
random.seed(7)
for n,m in ((5,6),(6,8)):
    edges=[]
    while len(edges)<m:
        u=random.randrange(n); v=random.randrange(n)
        if u!=v and tuple(sorted((u,v))) not in [tuple(sorted(e)) for e in edges]: edges.append((u,v))
    A=brute_W(n,edges); B=redpoly(n,edges)
    print("n=%d edges=%s"%(n,edges))
    print("   sum K*W      =",sp.factor(A))
    print("   sum w*P      =",sp.factor(B))
    print("   equal:",sp.expand(A-B)==0)
    print("   [z^4] of it  =",sp.Poly(A,Z).coeff_monomial(Z**4) if sp.Poly(A,Z).degree()>=4 else 0)
print()
# ---------- (b) universality: arbitrary weights on (k,a,k',a') cells?  Try full arbitrary
# w(pi,pi') -> we test the linear functional  L(w) = sum_{pairs} w * [z^4]P  on arbitrary w.
# Take n=5: build matrix of coefficients c_{ij} = [z^4]P(type_i,type_j) and see if L vanishes
# for ALL w, i.e. whether c_{ij} == 0.
n=5; P_=partitions_of(n)
ty=[TP.index(pt(pi,terms)) for pi in P_]; kk=[nblocks(pi) for pi in P_]
c4={}
def c4of(a,k,b,k2):
    key=(a,k,b,k2)
    if key not in c4:
        P=Ppoly(a,k,b,k2)
        c4[key]=sp.Div(1) if False else (sp.Poly(P,Z).coeff_monomial(Z**4) if sp.Poly(P,Z).degree()>=4 else 0)
    return c4[key]
nz=0
for i in range(len(P_)):
    for j in range(len(P_)):
        v=c4of(ty[i],kk[i],ty[j],kk[j])
        if v!=0: nz+=1
print("n=5: pairs with nonzero [z^4]P :",nz,"/",len(P_)**2)
# group by type cell: how many (a,k,a',k') cells are nonzero
cells={}
for i in range(len(P_)):
    for j in range(len(P_)):
        cells[(ty[i],kk[i],ty[j],kk[j])]=c4of(ty[i],kk[i],ty[j],kk[j])
print("nonzero type cells:",sum(1 for v in cells.values() if v!=0),"/",len(cells))
print("weights for cells (all, incl zeros):",len(cells))
