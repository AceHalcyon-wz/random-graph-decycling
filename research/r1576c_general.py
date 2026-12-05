
# -*- coding: utf-8 -*-
# R1576-A gate: typed (graded) double-partition identity for k=4 terminals, numeric x,y, several graphs
from fractions import Fraction as F
import random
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
        kk=len({pi[v] for v in vs}); f=1
        for t in range(2,kk): f*=t
        val*=((-1)**(kk-1))*f
    return val
def finer(a,b):
    for i in range(len(a)):
        for j in range(len(a)):
            if a[i]==a[j] and b[i]!=b[j]: return False
    return True
def tcoarser(rho,tau,terms):
    for i in range(len(rho)):
        for j in range(len(rho)):
            if rho[i]==rho[j] and tau[terms[i]]!=tau[terms[j]]: return False
    return True
def lab_of(n,edges,mask):
    p=list(range(n))
    def f(a):
        while p[a]!=a: p[a]=p[p[a]]; a=p[a]
        return a
    for idx,(u,v) in enumerate(edges):
        if mask>>idx&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    roots={}; out=[]
    for v in range(n):
        r=f(v)
        if r not in roots: roots[r]=len(roots)
        out.append(roots[r])
    return out,nblocks(out)
def canon(v):
    m={}; out=[]
    for a in v:
        if a not in m: m[a]=len(m)
        out.append(m[a])
    return tuple(out)
def run(n,edges,terms,x,y,TP):
    m=len(edges); P=partitions_of(n); np_=len(P); full=(1<<m)-1
    gx=[[0]*np_ for _ in TP]; gy=[[0]*np_ for _ in TP]
    for ri,rho in enumerate(TP):
        for i,pi in enumerate(P):
            sx=0; sy=0
            for j,tau in enumerate(P):
                mu=mobius(pi,tau)
                if mu==0: continue
                if not tcoarser(rho,tau,terms): continue
                sx+=mu*(x**nblocks(tau)); sy+=mu*(y**nblocks(tau))
            gx[ri][i]=sx; gy[ri][i]=sy
    W=[[0]*len(TP) for _ in TP]
    ov=[[0]*np_ for _ in range(np_)]; fe=[[False]*np_ for _ in range(np_)]
    for i,pi in enumerate(P):
        for j,sg in enumerate(P):
            fct=1; ok=True
            for (u,v) in edges:
                a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                if a and b: fct*=2
                elif a or b: pass
                else: ok=False; break
            fe[i][j]=ok; ov[i][j]=fct
    for ri in range(len(TP)):
        for si in range(len(TP)):
            tot=0
            for i in range(np_):
                g1=gx[ri][i]
                if g1==0: continue
                for j in range(np_):
                    if not fe[i][j]: continue
                    g2=gy[si][j]
                    if g2==0: continue
                    tot+=g1*g2*ov[i][j]
            W[ri][si]=tot
    Vf={}
    for ia,pa in enumerate(TP):
        for ib,pb in enumerate(TP):
            tot=0
            for ri,rho in enumerate(TP):
                if not finer(pa,rho): continue
                ma=mobius(pa,rho)
                if ma==0: continue
                for si,sg in enumerate(TP):
                    if not finer(pb,sg): continue
                    mb=mobius(pb,sg)
                    if mb==0: continue
                    tot+=ma*mb*W[ri][si]
            if tot: Vf[(pa,pb)]=tot
    Vd={}
    for mask in range(1<<m):
        la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,full^mask)
        ta=canon(tuple(la[q] for q in terms)); tb=canon(tuple(lb[q] for q in terms))
        Vd[(ta,tb)]=Vd.get((ta,tb),0)+(x**cA)*(y**cB)
    bad=[(k,Vd.get(k,0),Vf.get(k,0)) for k in set(Vd)|set(Vf) if Vd.get(k,0)!=Vf.get(k,0)]
    return bad,Vd,Vf
random.seed(19)
# k=4 terminals 0,1,2,3
n=6; allp=[(i,j) for i in range(n) for j in range(i+1,n)]
TP4=partitions_of(4)
tot_bad=0; tot_cases=0
for trial in range(3):
    E=random.sample(allp,8)
    for (x,y) in [(3,2),(1,1),(2,5)]:
        bad,Vd,Vf=run(n,E,(0,1,2,3),x,y,TP4); tot_cases+=1
        if bad:
            tot_bad+=1; print('FAIL',E,x,y,len(bad),bad[:3])
print('k=4 cases',tot_cases,'failing',tot_bad,'types TP4',len(TP4))
# k=5 check on n=6
TP5=partitions_of(5)
tot_bad5=0
for trial in range(2):
    E=random.sample(allp,7)
    bad,Vd,Vf=run(n,E,(0,1,2,3,4),2,3,TP5)
    if bad: tot_bad5+=1; print('FAIL k5',E,len(bad),bad[:2])
print('k=5 failing',tot_bad5)
