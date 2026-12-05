# -*- coding: utf-8 -*-
# r1612a_excess.py : (A4) conditional excess-rate profile on the fixed pair.
# n=12 d=4 k=8 r=5. Record (pf1, pf2, exc1, exc2) where
# exc_i = e(A_i) - (k - comps_i)  (total cyclomatic excess of copy i).
# Report: P[pf2 | exc1 bucket] vs P[pf2]  and joint (exc1,exc2) histogram
# among pf1 samples — direct measurement of the conditional excess rate.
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

def stats(edges, vs, n):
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
    e=sum(deg)//2; comps=len(cdeg)
    exc=e-(len(vs)-comps)
    return pf, exc

def main():
    rng=Rng(20261126)
    n=12
    A1=set(range(8)); R=set(range(5)); A2=R|{8,9,10}
    edges=circulant4(n); m=len(edges); eset=set(edges)
    MEAS=600000; SWAP=300
    tot=dict(n=0,pf1=0,pf2=0,joint=0)
    byexc1={}
    bypair={}
    for it in range(MEAS):
        for _ in range(SWAP):
            i=rng.below(m); j=rng.below(m)
            if i==j: continue
            (a,b)=edges[i]; (c,dd)=edges[j]
            if len({a,b,c,dd})<4: continue
            n1=(min(a,c),max(a,c)); n2=(min(b,dd),max(b,dd))
            if n1 in eset or n2 in eset: continue
            eset.discard(edges[i]); eset.discard(edges[j])
            edges[i]=n1; edges[j]=n2; eset.add(n1); eset.add(n2)
        pf1,exc1=stats(edges,A1,n)
        pf2,exc2=stats(edges,A2,n)
        tot['n']+=1; tot['pf1']+=pf1; tot['pf2']+=pf2
        if pf1 and pf2: tot['joint']+=1
        b=byexc1.setdefault(min(exc1,6),dict(n=0,pf2=0))
        b['n']+=1; b['pf2']+=pf2
        if pf1:
            bp=bypair.setdefault((min(exc1,6),min(exc2,6)),0)
            bypair[(min(exc1,6),min(exc2,6))]=bp+1
        if (it+1)%200000==0: print(it+1,tot,flush=True)
    P2=tot['pf2']/tot['n']
    print('P2 marginal:',round(P2,5))
    print('P[pf2 | exc1 bucket]:')
    for k in sorted(byexc1):
        v=byexc1[k]
        print(f'  exc1={k}: n={v["n"]} P2={v["pf2"]/v["n"]:.5f}')
    print('exc2 histogram among pf1 samples:')
    tot_pf1=sum(bypair.values())
    for k in sorted(bypair):
        print(f'  exc1={k[0]},exc2={k[1]}: {bypair[k]} ({100.0*bypair[k]/tot_pf1:.1f}%)')
    out=dict(P2=P2,
             P2_given_exc1={str(k):byexc1[k]['pf2']/byexc1[k]['n'] for k in sorted(byexc1)},
             n_given_exc1={str(k):byexc1[k]['n'] for k in sorted(byexc1)},
             exc_hist_pf1={str(k):bypair[k] for k in sorted(bypair)})
    print('JSON_BEGIN'); print(json.dumps(out,ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
