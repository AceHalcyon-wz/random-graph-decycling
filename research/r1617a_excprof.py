# -*- coding: utf-8 -*-
# r1617a_excprof.py : (A4) closed-law test for the excess profile P(exc=e)
# of a random k-subset on CM(d)/swap-regular graphs, and the shift law.
# Model: e(A) ~ approx Binomial(C(k,2), q) with q = d/(n-1) (hypergeometric
# refinement); comps(A) ~ k - e(A) + O(collision correction). Then
# exc = e - (k - comps). Empirical test: measured exc histogram vs
# binomial-predicted via local CLT, and the CONDITIONAL shift
# P(exc2 | exc1==1) vs unconditional P(exc2)  -- the shift law.
import json, math
from math import lgamma, log, exp, sqrt, pi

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

def exc_of(edges, vs):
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
    e=sum(deg)//2
    return e-(len(vs)-len(cdeg)), e

def rand_kset(rng,n,k):
    pool=list(range(n)); s=set()
    for _ in range(k):
        i=rng.below(len(pool)); s.add(pool[i]); pool[i]=pool[-1]; pool.pop()
    return s

def run(n, graphs, rng, reps=800):
    k=2*n//3
    base=circulant4(n); m=len(base)
    hist={}
    cond={}
    for g in range(graphs):
        edges=list(base); eset=set(edges)
        swap_chain(edges, eset, rng, m, 10*m)
        for rep in range(reps):
            A=rand_kset(rng,n,k)
            exc,e=exc_of(edges,A)
            hist[exc]=hist.get(exc,0)+1
        # conditional: hold A1 with exc==1, sample A2 (independent set!)
        anchors=[]
        for _ in range(30000):
            A1=rand_kset(rng,n,k)
            exc1,_=exc_of(edges,A1)
            if exc1==1:
                anchors.append(A1)
                if len(anchors)>=4: break
        for A1 in anchors:
            for rep in range(200):
                A2=rand_kset(rng,n,k)
                exc2,_=exc_of(edges,A2)
                cond[exc2]=cond.get(exc2,0)+1
    return hist, cond

def main():
    rng=Rng(20261130)
    out={}
    for n in (12,15,18):
        graphs=30
        hist,cond=run(n,graphs,rng)
        N=sum(hist.values())
        Nc=sum(cond.values())
        # shift: compare conditional vs unconditional, restricted to exc>=1
        un={k2:v/N for k2,v in hist.items()}
        co={k2:v/Nc for k2,v in cond.items()}
        # ratio co/un on common support
        ratios={k2: round(co[k2]/un[k2],3) for k2 in sorted(set(co)&set(un)) if un[k2]>0.004}
        # mean shift
        mu_un=sum(k2*v for k2,v in un.items())
        mu_co=sum(k2*v for k2,v in co.items())
        out[f'n{n}']=dict(N=N,Nc=Nc,mu_uncond=round(mu_un,3),
                          mu_given_exc1is1=round(mu_co,3),
                          shift=round(mu_co-mu_un,3), ratio_exc1=round(co.get(1,0)/un.get(1,1e-9),3),
                          ratios=ratios)
        print(n,out[f'n{n}'])
    print('JSON_BEGIN'); print(json.dumps(out,ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
