# -*- coding: utf-8 -*-
# r1596a_rho.py : (A4) correlation-factor profile rho(r) = p(r)/p0^2 for the
# overlap decomposition of E[X^2] (induced pseudoforest k-subsets, d-regular
# via swap sampler). Exact per-graph pair enumeration (R1595 engine core);
# exchangeability identity: E[X^2] = sum_r c(r) p(r), c(r)=C(n,k)C(k,r)C(n-k,k-r).
# Gates: diagonal p(k) == p0 per point; sum_r c(r) == C(n,k)^2.
# Deterministic xorshift; JSON on stdout.
import json
from math import comb
from itertools import combinations

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def sample_dregular(n, d, rng, swaps):
    stubs=list(range(n))*d
    edges=None
    for _ in range(300):
        perm=stubs[:]
        for i in range(len(perm)-1,0,-1):
            j=rng.below(i+1); perm[i],perm[j]=perm[j],perm[i]
        ok=True; es=[]; used=set()
        for i in range(0,len(perm),2):
            a,b=perm[i],perm[i+1]
            if a==b: ok=False; break
            key=(min(a,b),max(a,b))
            if key in used: ok=False; break
            used.add(key); es.append(key)
        if ok: edges=es; break
    if edges is None: return None
    m=len(edges)
    eset=set(edges)
    for _ in range(swaps):
        i=rng.below(m); j=rng.below(m)
        if i==j: continue
        (a,b)=edges[i]; (c,dd)=edges[j]
        if len({a,b,c,dd})<4: continue
        n1=(min(a,c),max(a,c)); n2=(min(b,dd),max(b,dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i]=n1; edges[j]=n2; eset.add(n1); eset.add(n2)
    return edges

def pf_masks(n, edges, k):
    adj=[0]*n
    for (a,b) in edges:
        adj[a]|=1<<b; adj[b]|=1<<a
    res=[]
    for cb in combinations(range(n),k):
        mask=0
        for v in cb: mask|=1<<v
        e=0
        for v in cb: e+=bin(adj[v]&mask).count('1')
        if e>2*k: continue
        idx={v:i for i,v in enumerate(cb)}
        par=list(range(k))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        for v in cb:
            w=adj[v]&mask
            while w:
                lb=w&(-w); u=lb.bit_length()-1
                if u>v:
                    ri,rj=find(idx[v]),find(idx[u])
                    if ri!=rj: par[ri]=rj
                w^=lb
        ed={}; sz={}
        for v in cb:
            r=find(idx[v]); sz[r]=sz.get(r,0)+1
            ed[r]=ed.get(r,0)+bin(adj[v]&mask).count('1')
        if all(ed[r]<=2*sz[r] for r in ed):
            res.append(mask)
    return res

def pop(x):
    return bin(x).count('1')

def main():
    rng=Rng(20261116)
    out={}
    for n in (12,15,18,21):
        d=4; k=2*n//3
        assert 3*k==2*n
        Xs=[]; fsum={}
        graphs=0; tries=0
        target=30
        while graphs<target and tries<4*target:
            tries+=1
            edges=sample_dregular(n,d,rng,swaps=100*d*n)
            if edges is None: continue
            masks=pf_masks(n,edges,k)
            graphs+=1
            X=len(masks); Xs.append(X)
            for i,m1 in enumerate(masks):
                for m2 in masks:
                    r=pop(m1&m2)
                    fsum[r]=fsum.get(r,0)+1
        EX=sum(Xs)/len(Xs) if Xs else 0
        EX2=sum(x*x for x in Xs)/len(Xs) if Xs else 0
        tot=sum(fsum.values())
        p0=EX/comb(n,k)
        prof={}
        for r in range(max(0,2*k-n), k+1):
            cr=comb(n,k)*comb(k,r)*comb(n-k,k-r)
            fr=fsum.get(r,0)/graphs if graphs else 0
            p_r=(fr/cr) if cr else None
            rho=(p_r/(p0*p0)) if (p_r is not None and p0>0) else None
            prof[r]=dict(c=cr, fbar=round(fr,2),
                         p=('%.*e'%(3,p_r) if p_r is not None else None),
                         rho=(round(rho,3) if rho is not None else None))
        # gates
        csum=sum(prof[r]['c'] for r in prof)
        diag_p = prof[k]['p']
        gate_diag = (diag_p is not None and abs(float(diag_p)-p0)<=max(1e-9,1e-3*p0))
        gate_csum = (csum==comb(n,k)**2)
        out[f'n{n}']=dict(d=d,k=k,graphs=graphs,EX=round(EX,3),EX2=round(EX2,2),
                          p0=('%.4e'%p0 if p0 else None),
                          ratio=(round(EX2/(EX*EX),4) if EX>0 else None),
                          prof=prof,gate_diag=gate_diag,gate_csum=gate_csum)
        print(f'n{n}: graphs {graphs} EX {EX:.1f} ratio {EX2/EX/EX if EX>0 else None:.4f} diag {gate_diag} csum {gate_csum}')
        for r in sorted(prof):
            if prof[r]['rho'] is not None:
                print('  r',r,'rho',prof[r]['rho'])
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
