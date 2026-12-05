# -*- coding: utf-8 -*-
# r1614a_randpairs.py : (A4) random-pair (exc1,exc2) bucketing inside the
# exact engine. d=4, k=2n/3, n=12..21, graphs via circulant+swap. For each
# graph: enumerate pf-subsets (masks); ALSO sample random k-subsets to get
# the exc profile of typical sets. Key measured quantities per n:
#   - among ordered pf-pairs (overlap r* +-1): P[exc2==1 | exc1==1] is 1
#     trivially (both pf => both exc==1). Instead measure on TYPICAL pairs:
#     sample pairs (A1 pf, A2 random) and (A1 random exc=e1, A2 pf) to get
#     the joint exc law: sample random k-subset A1; record exc1 and whether
#     an independent random A2 (overlap r*) is pf. Deliver:
#     P2 | exc1 buckets (random pairs) => budget law on typical sets.
import json
from itertools import combinations
from math import lgamma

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

def run(n, graphs, rng):
    k=2*n//3; r=round(k*k/n)
    base=circulant4(n); m=len(base)
    byexc={}
    pfsample=dict(n=0,pf=0)   # marginal P2 on random sets at overlap r* mix
    for g in range(graphs):
        edges=list(base); eset=set(edges)
        swap_chain(edges, eset, rng, m, 30*m)
        # A1: random k-subset; A2: random with overlap r* of A1
        for rep in range(300):
            A1=set()
            pool=list(range(n))
            for _ in range(k):
                i=rng.below(len(pool)); A1.add(pool[i]); pool[i]=pool[-1]; pool.pop()
            rest_out=list(A1); rest_in=[v for v in range(n) if v not in A1]
            A2=set()
            # r* from A1, k-r* from complement
            picked=set()
            for _ in range(r):
                i=rng.below(len(rest_out)); picked.add(rest_out[i]); rest_out[i]=rest_out[-1]; rest_out.pop()
            for _ in range(k-r):
                i=rng.below(len(rest_in)); picked.add(rest_in[i]); rest_in[i]=rest_in[-1]; rest_in.pop()
            A2=picked
            pf1,exc1=stats(edges,A1)
            pf2,exc2=stats(edges,A2)
            b=byexc.setdefault(min(exc1,8),dict(n=0,pf2=0,exc2pf=0))
            b['n']+=1; b['pf2']+=pf2
            if pf2: b['exc2pf']+= (exc2==1)
            pfsample['n']+=1; pfsample['pf']+=pf2
    return byexc, pfsample

def main():
    rng=Rng(20261128)
    out={}
    for n in (12,15,18,21):
        graphs = 12 if n<=15 else 8
        byexc, pfs = run(n, graphs, rng)
        P2=pfs['pf']/pfs['n']
        row=dict(n=n,P2=round(P2,5),law={})
        for k in sorted(byexc):
            v=byexc[k]
            row['law'][str(k)]=dict(n=v['n'],P2=round(v['pf2']/v['n'],5),
                                    rel=round((v['pf2']/v['n'])/P2,3) if P2>0 else None)
        out[f'n{n}']=row
        print(n,'P2',round(P2,5))
        for k in sorted(byexc):
            print('  exc1',k,out[f'n{n}']['law'][str(k)])
    print('JSON_BEGIN'); print(json.dumps(out,ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
