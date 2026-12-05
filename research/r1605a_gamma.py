# -*- coding: utf-8 -*-
# r1605a_gamma.py : (A4) gamma-split variational model for the fixed-pair
# joint probability, calibrated DIRECTLY by measurement (no analytic Phi_1).
# Fixed pair n=12 d=4 k=8 r=5. Carrier (R1604): gamma = allocation of the
# dr=20 R-stubs among targets S(3 vtx)/T(3)/U(4). Per-sample we record the
# split vector n = (nRS, nRT, nRU, nRR/2-int-pairs...) simplified: count
# R-stubs whose partner is in S, T, U, R. Bucket by (nS, nT) (nR folded).
# Model: p = SUM_{nS,nT} P(nS,nT) * P1(nS,nT) * P2(nS,nT)
#        p0_i = SUM P(nS,nT) * Pi(nS,nT)
# This is the tightest split-stratified independence model; if rho_model
# ~ rho_measured, the gamma-carrier picture is quantitatively closed.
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

def pf_check(edges, vs):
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
    return all(cdeg[r2]<=2*sz[r2] for r2 in cdeg)

def main():
    rng=Rng(20261125)
    n=12
    A1=set(range(8)); R=set(range(5)); S={5,6,7}; T={8,9,10}; U={11}
    A2=R|T
    edges=circulant4(n); m=len(edges); eset=set(edges)
    MEAS=1200000; SWAP=300
    tot=dict(n=0,pf1=0,pf2=0,joint=0)
    bysplit={}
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
        pf1=pf_check(edges,A1); pf2=pf_check(edges,A2)
        # count R-stub endpoints by partner block (stub = endpoint at R vertex)
        nS=nT=nU=nR=0
        for (a,b) in edges:
            if a in R and b not in R:
                t = 'S' if b in S else ('T' if b in T else 'U')
                if t=='S': nS+=1
                elif t=='T': nT+=1
                else: nU+=1
            elif b in R and a not in R:
                t = 'S' if a in S else ('T' if a in T else 'U')
                if t=='S': nS+=1
                elif t=='T': nT+=1
                else: nU+=1
        key=(nS,nT)
        tot['n']+=1; tot['pf1']+=pf1; tot['pf2']+=pf2
        j=(pf1 and pf2)
        if j: tot['joint']+=1
        b=bysplit.setdefault(key,dict(n=0,pf1=0,pf2=0,joint=0))
        b['n']+=1; b['pf1']+=pf1; b['pf2']+=pf2
        if j: b['joint']+=1
        if (it+1)%300000==0: print(it+1,tot,flush=True)
    P1=tot['pf1']/tot['n']; P2=tot['pf2']/tot['n']; Pj=tot['joint']/tot['n']
    rho=Pj/(P1*P2)
    num=0.0; d1=0.0; d2=0.0; N=tot['n']
    buckets=[v for v in bysplit.values() if v['n']>=2000]
    for v in buckets:
        w=v['n']/N
        num+=w*(v['pf1']/v['n'])*(v['pf2']/v['n'])
        d1+=w*(v['pf1']/v['n']); d2+=w*(v['pf2']/v['n'])
    cov=sum(v['n'] for v in buckets)/N
    rho_model=num/(d1*d2)
    out=dict(P1=P1,P2=P2,rho=rho,joint_events=tot['joint'],
             n_splits=len(bysplit), big_buckets=len(buckets), coverage=round(cov,4),
             rho_splitstratified=round(rho_model,4),
             P2_given_pf1=tot['joint']/max(1,tot['pf1']))
    print(json.dumps(out,ensure_ascii=False))
    # dump key buckets sorted by joint content and by pf1*pf2 mass
    inter=[(k,v) for k,v in sorted(bysplit.items()) if v['joint']>0]
    print('joint-bearing splits:',[(k,v['n'],v['pf1'],v['pf2'],v['joint']) for k,v in inter])
    print('JSON_BEGIN'); print(json.dumps(dict(out=out,
        joint_splits=[[list(k),v['n'],v['pf1'],v['pf2'],v['joint']] for k,v in inter]),
        ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
