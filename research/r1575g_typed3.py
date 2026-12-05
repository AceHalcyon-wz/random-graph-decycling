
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
        k=len({pi[v] for v in vs}); f=1
        for t in range(2,k): f*=t
        val*=((-1)**(k-1))*f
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
def term_of(lab,terms):
    t=[lab[x] for x in terms]
    if t[0]==t[1]==t[2]: return 0
    if t[0]==t[1]: return 1
    if t[0]==t[2]: return 2
    if t[1]==t[2]: return 3
    return 4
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
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
def run(n,edges,terms,x,y,P):
    m=len(edges); full=(1<<m)-1
    def build(z):
        g=[[F(0)]*len(P) for _ in TP]
        for ri,rho in enumerate(TP):
            for i,pi in enumerate(P):
                s=F(0)
                for j,tau in enumerate(P):
                    mu=mobius(pi,tau)
                    if mu==0: continue
                    if not tcoarser(rho,tau,terms): continue
                    s+=mu*(z**nblocks(tau))
                g[ri][i]=s
        return g
    gx=build(x); gy=build(y)
    W=[[F(0)]*5 for _ in range(5)]
    for ri in range(5):
        for si in range(5):
            tot=F(0)
            for i,pi in enumerate(P):
                if gx[ri][i]==0: continue
                for j,sg in enumerate(P):
                    if gy[si][j]==0: continue
                    f=1; ok=True
                    for k,(u,v) in enumerate(edges):
                        a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                        if a and b: f*=2
                        elif a or b: pass
                        else: ok=False; break
                    if not ok: continue
                    tot+= gx[ri][i]*gy[si][j]*f
            W[ri][si]=tot
    V=[[F(0)]*5 for _ in range(5)]
    for ia in range(5):
        pa=TP[ia]
        for ib in range(5):
            pb=TP[ib]; tot=F(0)
            for ri,rho in enumerate(TP):
                if not finer(pa,rho): continue
                ma=mobius(pa,rho)
                if ma==0: continue
                for si,sg in enumerate(TP):
                    if not finer(pb,sg): continue
                    mb=mobius(pb,sg)
                    if mb==0: continue
                    tot+= ma*mb*W[ri][si]
            V[ia][ib]=tot
    D=[[F(0)]*5 for _ in range(5)]
    for mask in range(1<<m):
        la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,full^mask)
        D[term_of(la,terms)][term_of(lb,terms)]+=(x**cA)*(y**cB)
    bad=[(a,b,D[a][b],V[a][b]) for a in range(5) for b in range(5) if D[a][b]!=V[a][b]]
    return bad,D,V
random.seed(5)
allp=  [(i,j) for i in range(5) for j in range(i+1,5)]
P=partitions_of(5)
tn=0; nbad=0
for _ in range(5):
    E=random.sample(allp,6)
    for (x,y) in [(F(3),F(2)),(F(5,2),F(7,3)),(F(1),F(1))]:
        bad,D,V=run(5,E,(0,1,2),x,y,P); tn+=1
        if bad: nbad+=1; print('FAIL',E,x,y,len(bad),bad[:3])
print('runs',tn,'mismatch runs',nbad)
# also n=6 example
P6=partitions_of(6)
E6=[(0,4),(1,5),(2,3),(3,4),(4,5),(0,5),(1,3)]
for (x,y) in [(F(3),F(2)),(F(7,3),F(5,2))]:
    bad,D,V=run(6,E6,(0,1,2),x,y,P6); print('n6 bad',len(bad),bad[:2])
