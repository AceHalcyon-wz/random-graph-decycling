# -*- coding: utf-8 -*-
# r1613a_nscale.py : (A4) n-scaling of the budget-conservation conditional.
# Fixed-pair, d=4, k=2n/3, r=k^2/n rounded. Measure across n:
#   P2, P[pf2|exc1=1]  (= conditional excess rate, directly),
#   implied rho_fp = Pjoint/(P1*P2),
#   ratio  P[pf2|exc1=1]/P2   (budget-conservation suppression factor).
# If ratio ~ Theta(1) (n-flat), the mechanism closes rho=Theta(1) at all n.
import json

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def circulant4(n):
    es=set()
    for s in (1,2):
        for i in range(n):
            es.add((min(i,(i+s)%n),max(i,(i+s)%n)))
    return sorted(es)

def stats(edges, vs):
    idx={v:i for i,v in enumerate(vs)}
    par=list(range(len(vs)))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    deg=[0]*len(vs)
    for (a,b) in edges:
        if a in idx and b in idx:
            deg[idx[a]]+=1; deg[idx[b]]+=1
    for (a,b) in edges:
        if a in idx and b in idx:
            ra,rb=find(idx[a]),find(idx[b])
            if ra!=rb: par[ra]=rb
    cdeg={}; sz={}
    for v in vs:
        r2=find(idx[v]); cdeg[r2]=cdeg.get(r2,0)+deg[idx[v]]
        sz[r2]=sz.get(r2,0)+1
    pf=all(cdeg[r2]<=2*sz[r2] for r2 in cdeg)
    e=sum(deg)//2
    exc=e-(len(vs)-len(cdeg))
    return pf, exc

def run(n, MEAS, rng):
    k=2*n//3; r=round(k*k/n)
    A1=set(range(k))
    R=set(range(r))
    A2=set(range(r))|set(range(k, k+(k-r)))
    edges=circulant4(n); m=len(edges); eset=set(edges)
    tot=dict(n=0,pf1=0,pf2=0,joint=0)
    cond=dict(n=0,pf2=0)   # among exc1==1
    for it in range(MEAS):
        for _ in range(300):
            i=rng.below(m); j=rng.below(m)
            if i==j: continue
            (a,b)=edges[i]; (c,dd)=edges[j]
            if len({a,b,c,dd})<4: continue
            n1=(min(a,c),max(a,c)); n2=(min(b,dd),max(b,dd))
            if n1 in eset or n2 in eset: continue
            eset.discard(edges[i]); eset.discard(edges[j])
            edges[i]=n1; edges[j]=n2; eset.add(n1); eset.add(n2)
        pf1,exc1=stats(edges,A1)
        pf2,exc2=stats(edges,A2)
        tot['n']+=1; tot['pf1']+=pf1; tot['pf2']+=pf2
        if pf1 and pf2: tot['joint']+=1
        if exc1==1:
            cond['n']+=1; cond['pf2']+=pf2
    P1=tot['pf1']/tot['n']; P2=tot['pf2']/tot['n']
    Pj=tot['joint']/tot['n']
    P2c=cond['pf2']/max(1,cond['n'])
    return dict(n=n,k=k,r=r,exc1_eq1_n=cond['n'],
                P1=round(P1,6),P2=round(P2,6),Pjoint=round(Pj,8),
                rho_fp=round(Pj/(P1*P2),4) if P1>0 and Pj>0 else None,
                P2_given_exc1is1=round(P2c,6),
                suppress=P2c/P2 if P2>0 else None)

rng=Rng(20261127)
rows=[]
for n,MEAS in [(12,300000),(15,250000),(18,200000),(21,150000)]:
    row=run(n,MEAS,rng)
    rows.append(row); print(row, flush=True)
print('suppress (=P[pf2|exc1=1]/P2) n-flat => mechanism closes rho=Theta(1)')
print('JSON_BEGIN'); print(json.dumps(rows,ensure_ascii=False)); print('JSON_END')
