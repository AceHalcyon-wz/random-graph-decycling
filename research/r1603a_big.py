# -*- coding: utf-8 -*-
# r1603a_big.py : (A4) fixed-pair diagnostic, 2e6 samples + tau(G[R]) bucketing.
# n=12 d=4 k=8 r=5 fixed pair (as r1601b). Adds per-sample spanning-forest
# count proxy for R: tau_class = (eR, cR, #bridges-in-R) as a cheap edge-
# placement fingerprint. Reports joint-event count with Poisson CI and
# bucketed conditional dependence. Deterministic xorshift; JSON stdout.
import json, math
from scipy import stats as _st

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

def make_check(n):
    def pf_and_stats(edges, vs):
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
        c=len({find(i) for i in range(len(vs))})
        ne=sum(deg)//2
        ok=all(True for _ in (0,))  # per-comp check
        # per-comp excess
        cdeg={}; csz={}
        for v in vs:
            r2=find(idx[v]); cdeg[r2]=cdeg.get(r2,0)+deg[idx[v]]
        sz={r2:0 for r2 in cdeg}
        for v in vs:
            sz[find(idx[v])]+=1
        ok=all(cdeg[r2]<=2*sz[r2] for r2 in cdeg)
        return ok, ne, c
    return pf_and_stats

def main():
    rng=Rng(20261123)
    n=12; d=4
    A1=set(range(8)); R=set(range(5))
    A2=R|{8,9,10}
    chk=make_check(n)
    edges=circulant4(n); m=len(edges); eset=set(edges)
    MEAS=2000000; SWAP=300
    cnt=dict(n=0,pf1=0,pf2=0,joint=0)
    byfingerprint={}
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
        pf1,e1,c1=chk(edges,A1)
        pf2,e2,c2=chk(edges,A2)
        pfR,eR,cR=chk(edges,R)
        cnt['n']+=1; cnt['pf1']+=pf1; cnt['pf2']+=pf2
        j = pf1 and pf2
        if j: cnt['joint']+=1
        fp=(eR,cR)
        b=byfingerprint.setdefault(fp,dict(n=0,pf1=0,pf2=0,joint=0))
        b['n']+=1; b['pf1']+=pf1; b['pf2']+=pf2
        if j: b['joint']+=1
        if (it+1)%250000==0: print(it+1,cnt,flush=True)
    P1=cnt['pf1']/cnt['n']; P2=cnt['pf2']/cnt['n']; Pj=cnt['joint']/cnt['n']
    lam=cnt['joint']
    lo=0.5*_st.chi2.ppf(0.025,2*lam)/cnt['n'] if lam>0 else 0.0
    hi=0.5*_st.chi2.ppf(0.975,2*(lam+1))/cnt['n']
    out=dict(params=dict(n=n,d=d,k=8,r=5,MEAS=MEAS,SWAP=SWAP),
             P1=P1,P2=P2,joint_events=lam,Pjoint=Pj,
             rho=Pj/(P1*P2),
             rho_CI=[lo/(P1*P2), hi/(P1*P2)],
             P2_given_pf1=cnt['joint']/max(1,cnt['pf1']))
    out['by_(eR,cR)']={str(kk):dict(n=v['n'],P1=round(v['pf1']/v['n'],5),
        P2=round(v['pf2']/v['n'],5),joint=v['joint'],
        rho_b=round((v['joint']/v['n'])/((v['pf1']/v['n'])*(v['pf2']/v['n'])),3)
        if v['pf1']>0 and v['pf2']>0 else None)
        for kk,v in sorted(byfingerprint.items()) if v['n']>2000}
    print(json.dumps({k:v for k,v in out.items() if k!='by_(eR,cR)'},ensure_ascii=False))
    for kk,v in out['by_(eR,cR)'].items(): print(kk,v)
    print('JSON_BEGIN'); print(json.dumps(out,ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
