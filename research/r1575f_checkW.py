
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
        k=len({pi[v] for v in vs}); f=1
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
x=F(3); y=F(2)
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
def build_g(x):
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
    return g
gx=build_g(x); gy=build_g(y)
def fall(x,k):
    r=F(1)
    for i in range(k): r*=(x-i)
    return r
# check g[bottom]==fall
bot=4  # TP index of (0,1,2)
badg=sum(1 for i,pi in enumerate(P) if gx[bot][i]!=fall(x,nblocks(pi)))
print('g[bottom] mismatches',badg)
def Wval(ri,si):
    tot=F(0)
    for i,pi in enumerate(P):
        if gx[ri][i]==0: continue
        for j,sg in enumerate(P):
            if gy[si][j]==0: continue
            f=1; ok=True
            for k,(u,v) in enumerate(E):
                a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                if a and b: f*=2
                elif a or b: pass
                else: ok=False; break
            if not ok: continue
            tot+= gx[ri][i]*gy[si][j]*f
    return tot
# direct W
def directW(ri,si):
    rho=TP[ri]; sg=TP[si]; tot=F(0); full=(1<<len(E))-1
    for mask in range(1<<len(E)):
        la,cA=lab_of(n,E,mask); lb,cB=lab_of(n,E,full^mask)
        if coarser_on_terms(rho,la,terms) and coarser_on_terms(sg,lb,terms):
            tot+= (x**cA)*(y**cB)
    return tot
for ri in range(5):
    for si in range(5):
        f=Wval(ri,si); d=directW(ri,si)
        mark='OK' if f==d else 'MISMATCH'
        if mark=='MISMATCH' or (ri==4 and si==4):
            print('W',TP[ri],TP[si],'formula',f,'direct',d,mark)
