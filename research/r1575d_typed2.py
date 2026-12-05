
# -*- coding: utf-8 -*-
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
def term_of(lab,terms):
    t=[lab[x] for x in terms]
    if t[0]==t[1]==t[2]: return 'I'
    if t[0]==t[1]: return 'T1'
    if t[0]==t[2]: return 'T2'
    if t[1]==t[2]: return 'P'
    return 'S'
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
    return out,len(roots)
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
TYS=['I','T1','T2','P','S']
def run(n,edges,terms,x,y):
    m=len(edges); full=(1<<m)-1
    P=partitions_of(n)
    # g[ri][i]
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
    W={}
    for ri in range(5):
        for si in range(5):
            tot=F(0)
            for i,pi in enumerate(P):
                if g[ri][i]==0: continue
                for j,sg in enumerate(P):
                    if g[si][j]==0: continue
                    f=1; ok=True
                    for k,(u,v) in enumerate(edges):
                        a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                        if a and b: f*=2
                        elif a or b: pass
                        else: ok=False; break
                    if not ok: continue
                    tot+= g[ri][i]*g[si][j]*f
            W[(ri,si)]=tot
    V={}
    for ia,ta in enumerate(TYS):
        pa=TP[ia]
        for ib,tb in enumerate(TYS):
            pb=TP[ib]
            tot=F(0)
            for ri,rho in enumerate(TP):
                if not coarser_on_terms(rho,pa,terms): continue
                ma=mobius(pa,rho)
                if ma==0: continue
                for si,sg in enumerate(TP):
                    if not coarser_on_terms(sg,pb,terms): continue
                    mb=mobius(pb,sg)
                    if mb==0: continue
                    tot+= ma*mb*W[(ri,si)]
            V[(ta,tb)]=tot
    D={}
    for mask in range(1<<m):
        la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,full^mask)
        ta=term_of(la,terms); tb=term_of(lb,terms)
        D[(ta,tb)]=D.get((ta,tb),F(0))+(x**cA)*(y**cB)
    for k in list(V): D.setdefault(k,F(0))
    bad=[k for k in D if D[k]!=V[k]]
    return bad,D,V
random.seed(3)
allpairs=[(i,j) for i in range(5) for j in range(i+1,5)]
tn=0; nbad=0
for _ in range(3):
    E=random.sample(allpairs,6)
    for (x,y) in [(F(3),F(2)),(F(5,2),F(7,3))]:
        bad,D,V=run(5,E,(0,1,2),x,y); tn+=1
        if bad: nbad+=1; print('FAIL',E,x,y,len(bad),bad[:3])
print('runs',tn,'mismatch runs',nbad)
