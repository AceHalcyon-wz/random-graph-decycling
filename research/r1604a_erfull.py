# -*- coding: utf-8 -*-
# r1604a_erfull.py : (A4) condition on the FULL R-edge set E_R (exact shared
# structure). Fixed pair n=12 d=4 k=8 r=5 (as r1601b/r1603a). Per-sample hash
# of E_R; per-hash (n, pf1, pf2, joint). Model test:
#   rho|E_R = [SUM_h w_h P1_h P2_h] / [ (SUM w_h P1_h)(SUM w_h P2_h) ]
# If ~1: suppression fully carried by exact R-edge placement; Phi_2 =
# sum over E_R. If still <<1: residual interaction beyond ALL shared R-edges
# (degree-budget competition of R-stubs toward S vs T).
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
    rng=Rng(20261124)
    n=12
    A1=set(range(8)); R=set(range(5)); A2=R|{8,9,10}
    edges=circulant4(n); m=len(edges); eset=set(edges)
    MEAS=1200000; SWAP=300
    tot=dict(n=0,pf1=0,pf2=0,joint=0)
    byER={}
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
        h=frozenset(e for e in edges if e[0] in R and e[1] in R)
        tot['n']+=1; tot['pf1']+=pf1; tot['pf2']+=pf2
        j=(pf1 and pf2)
        if j: tot['joint']+=1
        b=byER.setdefault(h,dict(n=0,pf1=0,pf2=0,joint=0))
        b['n']+=1; b['pf1']+=pf1; b['pf2']+=pf2
        if j: b['joint']+=1
        if (it+1)%200000==0: print(it+1,tot,flush=True)
    P1=tot['pf1']/tot['n']; P2=tot['pf2']/tot['n']; Pj=tot['joint']/tot['n']
    # model: independence given full E_R
    num=0.0; d1=0.0; d2=0.0; N=tot['n']
    # only hashes with meaningful mass
    hashes=sorted(byER.values(), key=lambda v:-v['n'])
    top=hashes[:400]
    for v in top:
        w=v['n']/N
        num+=w*(v['pf1']/v['n'])*(v['pf2']/v['n'])
        d1+=w*(v['pf1']/v['n']); d2+=w*(v['pf2']/v['n'])
    rho_model=num/(d1*d2)
    # within-hash pooled estimate using only hashes with >=1 joint or big n
    # measure mass coverage
    cov=sum(v['n'] for v in top)/N
    out=dict(P1=P1,P2=P2,Pjoint=Pj,rho=Pj/(P1*P2),joint_events=tot['joint'],
             n_hashes=len(byER), top400_cov=cov,
             rho_indep_given_fullER_top400=rho_model,
             note='rho_model uses top-400 E_R hashes by mass; joint-rich hashes:'
            )
    print(json.dumps({k:v for k,v in out.items() if k!='note'},ensure_ascii=False))
    jh=[(v['n'],v['pf1'],v['pf2'],v['joint']) for v in byER.values() if v['joint']>0]
    print('hashes with joint events:',len(jh), jh[:12])
    print('JSON_BEGIN'); print(json.dumps(out,ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
