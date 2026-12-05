
# -*- coding: utf-8 -*-
# R1575-B: type-decorated double-partition formula (terminal-lattice Mobius transform), numeric check
from fractions import Fraction as F
import random, itertools
def partitions_of(n):
    res=[]
    def rec(i,cur,mx):
        if i==n: res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return res
def blocks(pi): return [len(set(pi))]+[]  # unused
def nblocks(pi): return len(set(pi))
def mobius(pi,tau):
    # mu(pi,tau) for pi <= tau (pi finer); 0 if not finer
    for i in range(len(pi)):
        for j in range(len(pi)):
            if pi[i]==pi[j] and tau[i]!=tau[j]: return 0
    # blocks of tau
    bs={}
    for i,b in enumerate(tau): bs.setdefault(b,[]).append(i)
    val=1
    for b,vs in bs.items():
        marks={pi[v] for v in vs}
        k=len(marks)
        # (-1)^(k-1) (k-1)!
        f=1
        for t in range(2,k): f*=t
        val*= ((-1)**(k-1))*f
    return val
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
# terminal partitions of 3 terminals (as tuples over positions 0..2)
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]  # I, T1? (careful), ...
def tp_of_type(ty):
    return {'I':(0,0,0),'T1':(0,0,1),'T2':(0,1,0),'P':(0,1,1),'S':(0,1,2)}[ty]
def coarser(a,b):
    # is terminal-partition a coarser-or-equal than b (a >= b): b's blocks inside a's blocks
    for i in range(3):
        for j in range(3):
            if b[i]==b[j] and a[i]!=a[j]: return False
    return True
def run(n,edges,terms,x,y):
    m=len(edges); full=(1<<m)-1
    P=partitions_of(n)
    Epi=[]
    for pi in P:
        s=0
        for k,(u,v) in enumerate(edges):
            if pi[u]==pi[v]: s|=1<<k
        Epi.append(s)
    # g[rho][i] for rho index in TP
    g=[[F(0)]*len(P) for _ in TP]
    for ri,rho in enumerate(TP):
        for i,pi in enumerate(P):
            # pi as partition of V; terminal rho must be coarser than pi|terminals
            tp=tuple(pi[t] for t in terms)
            norm={}; tpn=[]
            for v in tp:
                if v not in norm: norm[v]=len(norm)
                tpn.append(norm[v])
            tpn=tuple(tpn)
            if not coarser(rho,tpn): continue
            s=F(0)
            for j,tau in enumerate(P):
                mu=mobius(pi,tau)
                if mu==0: continue
                s+= mu*(x**nblocks(tau))
            g[ri][i]=s
    W={}
    for ri in range(len(TP)):
        for si in range(len(TP)):
            tot=F(0)
            for i,pi in enumerate(P):
                if g[ri][i]==0: continue
                for j,sg in enumerate(P):
                    if g[si][j]==0: continue
                    f=1
                    ok=True
                    for k,(u,v) in enumerate(edges):
                        a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                        if a and b: f*=2
                        elif a or b: pass
                        else: ok=False; break
                    if not ok: continue
                    tot+= g[ri][i]*g[si][j]*f
            W[(ri,si)]=tot
    # exact types via Mobius on Pi_3
    def mu3(a,b):
        return mobius([a[0],a[1],a[2]],[b[0],b[1],b[2]]) if coarser(b,a) else 0
    # careful: mu(alpha,rho) with alpha <= rho
    V={}
    for ta,pa in zip(['I','T1','T2','P','S'],TP):
        for tb,pb in zip(['I','T1','T2','P','S'],TP):
            tot=F(0)
            for ri,rho in enumerate(TP):
                if not coarser(rho,pa): continue
                ma=mobius(pa,rho)
                if ma==0: continue
                for si,sg in enumerate(TP):
                    if not coarser(sg,pb): continue
                    mb=mobius(pb,sg)
                    if mb==0: continue
                    tot+= ma*mb*W[(ri,si)]
            V[(ta,tb)]=tot
    # direct
    D={}
    for mask in range(1<<m):
        la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,full^mask)
        ta=term_of(la,terms); tb=term_of(lb,terms)
        D[(ta,tb)]=D.get((ta,tb),F(0))+(x**cA)*(y**cB)
    for k in V: D.setdefault(k,F(0))
    bad=[k for k in D if D[k]!=V[k]]
    return bad,D,V
random.seed(3)
allpairs=[(i,j) for i in range(5) for j in range(i+1,5)]
tn=0; nbad=0
for _ in range(3):
    E=random.sample(allpairs,6)
    for (x,y) in [(F(3),F(2)),(F(5,2),F(7,3))]:
        bad,D,V=run(5,E,(0,1,2),x,y); tn+=1
        if bad: nbad+=1; print('FAIL',E,x,y,bad[:4],[(D[k],V[k]) for k in bad[:2]])
print('runs',tn,'with mismatches',nbad)
E=[(0,1),(0,2),(0,3),(0,4),(1,2),(3,4)]
bad,D,V=run(5,E,(0,1,2),F(3),F(2))
print('sample SI',D[('S','I')],V[('S','I')])
