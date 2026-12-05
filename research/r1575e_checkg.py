
# -*- coding: utf-8 -*-
from fractions import Fraction as F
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
        k=len({pi[v] for v in vs})
        f=1
        for t in range(2,k): f*=t
        val*=((-1)**(k-1))*f
    return val
def coarser_on_terms(rho,tau,terms):
    for i in range(len(rho)):
        for j in range(len(rho)):
            if rho[i]==rho[j] and tau[terms[i]]!=tau[terms[j]]: return False
    return True
def lab_of(n,edges,mask):
    p=list(range(n))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    for k,(u,v) in enumerate(edges):
        if mask>>k&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    roots={}; out=[]
    for v in range(n):
        r=f(v)
        if r not in roots: roots[r]=len(roots)
        out.append(roots[r])
    return out,nblocks(out)
n=5; terms=(0,1,2)
E=[(0,4),(2,4),(0,3),(2,3),(1,2),(3,4)]
P=partitions_of(n)
x=F(3)
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
# g
g=[[F(0)]*len(P) for _ in TP]
for ri,rho in enumerate(TP):
    for i,pi in enumerate(P):
        s=F(0)
        for j,tau in enumerate(P):
            mu=mobius(pi,tau)
            if mu==0: continue
            if not coarser_on_terms(rho,tau,terms): continue
            s+=mu*(x**nblocks(tau))
        g[ri][i]=s
# check pointwise: for each A, x^{cA}*1[pi(A)>=rho] ?= sum_{pi>=pi(A)} g[rho][pi]
bad=0
for mask in range(1<<len(E)):
    la,cA=lab_of(n,E,mask)
    for ri,rho in enumerate(TP):
        lhs=(x**cA)*(1 if coarser_on_terms(rho,la,terms) else 0)
        rhs=F(0)
        for i,pi in enumerate(P):
            if mobius(la,pi)==0: continue   # la <= pi
            rhs+=g[ri][i]
        if lhs!=rhs:
            bad+=1
            if bad<4: print('BAD',mask,ri,'lhs',lhs,'rhs',rhs,'la',la)
print('bad',bad,'of',(1<<len(E))*5)
