# -*- coding: utf-8 -*-
# r1616a_bigrun.py : (A4) endpoint-bucket mega-run for rel(1) at n=15/18.
# Importance-style boost: resample A2 only when exc1==1 is satisfied — but
# exc1 of A1 is independent of A2 choice, so just fix A1 sampling until we
# hold an exc1==1 A1, then sample many A2's. This is exact (A2 | A1).
# n=15: P(exc1==1) ~ 611/1.2e5 ~ 0.005 -> need ~200 exc1==1 draws per graph;
# then 300 A2 samples each => ~6e4 conditional samples with ~300 joint events.
import json
from itertools import combinations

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

def swap_chain(edges, eset, rng, m, swaps):
    for _ in range(swaps):
        i=rng.below(m); j=rng.below(m)
        if i==j: continue
        (a,b)=edges[i]; (c,dd)=edges[j]
        if len({a,b,c,dd})<4: continue
        n1=(min(a,c),max(a,c)); n2=(min(b,dd),max(b,dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i]=n1; edges[j]=n2; eset.add(n1); eset.add(n2)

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

def rand_kset(rng,n,k):
    pool=list(range(n)); s=set()
    for _ in range(k):
        i=rng.below(len(pool)); s.add(pool[i]); pool[i]=pool[-1]; pool.pop()
    return s

def run(n, graphs, rng):
    k=2*n//3; r=round(k*k/n)
    base=circulant4(n); m=len(base)
    # denominator: P2 on random pairs (overlap r*)
    den=dict(n=0,pf=0)
    # numerator: hold A1 with exc1==1; sample A2
    num=dict(n=0,pf=0, holds=0, tries=0)
    for g in range(graphs):
        edges=list(base); eset=set(edges)
        swap_chain(edges, eset, rng, m, 10*m)
        # get a few exc1==1 anchors
        anchors=[]
        for _ in range(60000):
            A1=rand_kset(rng,n,k)
            pf1,exc1=stats(edges,A1)
            num['tries']+=1
            if exc1==1:
                anchors.append(A1)
                if len(anchors)>=4: break
        num['holds']+=len(anchors)
        for A1 in anchors:
            for rep in range(400):
                # A2 with overlap r* of A1
                outl=list(A1); inl=[v for v in range(n) if v not in A1]
                A2=set()
                for _ in range(r):
                    i=rng.below(len(outl)); A2.add(outl[i]); outl[i]=outl[-1]; outl.pop()
                for _ in range(k-r):
                    i=rng.below(len(inl)); A2.add(inl[i]); inl[i]=inl[-1]; inl.pop()
                pf2,exc2=stats(edges,A2)
                num['n']+=1; num['pf']+=pf2
        # denominator samples
        for rep in range(600):
            A1=rand_kset(rng,n,k)
            outl=list(A1); inl=[v for v in range(n) if v not in A1]
            A2=set()
            for _ in range(r):
                i=rng.below(len(outl)); A2.add(outl[i]); outl[i]=outl[-1]; outl.pop()
            for _ in range(k-r):
                i=rng.below(len(inl)); A2.add(inl[i]); inl[i]=inl[-1]; inl.pop()
            pf2,_=stats(edges,A2)
            den['n']+=1; den['pf']+=pf2
    P2=den['pf']/den['n']
    P2c=num['pf']/num['n']
    return dict(n=n,P2=round(P2,5),P2_given_exc1is1=round(P2c,5),
                rel1=round(P2c/P2,4), num_n=num['n'], num_pf=num['pf'],
                anchors=num['holds'], tries_per_anchor=round(num['tries']/max(1,num['holds']),1))

rng=Rng(20261129)
rows=[]
for n,graphs in [(15,60),(18,60)]:
    row=run(n,graphs,rng)
    rows.append(row); print(row, flush=True)
print('engine rho_center: n=15 -> 0.549 ; n=18 -> 0.568')
print('JSON_BEGIN'); print(json.dumps(rows,ensure_ascii=False)); print('JSON_END')
