
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
class Rng:
    def __init__(s,seed): s.s=np.random.default_rng(seed)
    def rint(s,m): return int(s.s.integers(m))
    def shuffle(s,a): return [int(x) for x in s.s.permutation(np.asarray(a))]
def circulant(n,d):
    adj=[0]*n
    def add(u,v):
        if u!=v: adj[u]|=1<<v; adj[v]|=1<<u
    for s in range(1,d//2+1):
        for v in range(n): add(v,(v+s)%n)
    if d%2==1:
        for v in range(n//2): add(v,v+n//2)
    return adj
def edges_of(adj,n):
    return [(u,v) for u in range(n) for v in range(u+1,n) if (adj[u]>>v)&1]
def swap(adj,n,E,rng,swaps):
    adj=list(adj); E=list(E)
    for _ in range(swaps):
        i=rng.rint(len(E)); j=rng.rint(len(E))
        if i==j: continue
        a,b=E[i]; c,dd=E[j]
        if len({a,b,c,dd})<4: continue
        if (adj[a]>>c)&1 or (adj[b]>>dd)&1: continue
        adj[a]&=~(1<<b); adj[b]&=~(1<<a); adj[c]&=~(1<<dd); adj[dd]&=~(1<<c)
        adj[a]|=1<<c; adj[c]|=1<<a; adj[b]|=1<<dd; adj[dd]|=1<<b
        E[i]=(a,c); E[j]=(b,dd)
    return adj,E
def stats_f(n,d,s):
    e=d*n/2.0
    def P(j):
        r=1.0
        for i in range(j): r*=(s-i)/(n-i)
        return r
    p2,p3,p4=P(2),P(3),P(4)
    cherry=n*d*(d-1)/2.0; disj=e*(e-1)/2.0-cherry
    E1=e*p2; E2=E1+2*(cherry*p3+disj*p4)
    return E1,max(E2-E1*E1,0.0)
B={3:0.24999,4:0.33333,5:0.37844,6:0.42262,7:0.46002}
print("== exact per-graph identity test on NON-random d-regular graphs (circulant + swaps) ==")
print(" d  n  k  G   exact E/sd      graph-level means (MC 2000 sets/graph)          scatter")
rng=Rng(424242)
OUT=[]
for d,n,G in ((5,24,6),(5,30,6),(6,24,6),(6,30,6),(7,28,5),(7,34,5)):
    k=int(round((1-B[d])*n))
    E,V=stats_f(n,d,k); sd=math.sqrt(V)
    mus=[]; sds=[]
    for g in range(G):
        adj=circulant(n,d); E0=edges_of(adj,n); adj,E0=swap(adj,n,E0,rng,400+50*g)
        vals=[]
        for _ in range(2000):
            S=set(rng.shuffle(list(range(n)))[:k])
            vals.append(sum(1 for (u,v) in E0 if u in S and v in S))
        m=sum(vals)/len(vals); mus.append(m)
        sds.append(math.sqrt(max(sum(x*x for x in vals)/len(vals)-m*m,0)))
    mu=sum(mus)/len(mus); sm=math.sqrt(sum((x-mu)**2 for x in mus)/max(len(mus)-1,1))
    print(" %d  %2d %2d %2d  %8.4f/%7.4f  mean %.4f (sem %.4f) sd %.4f | ratios %.4f %.4f"%(
        d,n,k,G,E,sd,mu,sm,sum(sds)/len(sds),mu/E,(sum(sds)/len(sds))/sd))
    OUT.append(dict(d=d,n=n,k=k,G=G,exactE=E,exactSD=sd,measE=mu,semE=sm,measSD=sum(sds)/len(sds),rE=mu/E,rSD=(sum(sds)/len(sds))/sd))
import json as _j
_j.dump(OUT,open("logs/r1647d_circ.json","w"),indent=0)
