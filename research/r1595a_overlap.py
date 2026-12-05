# -*- coding: utf-8 -*-
# r1595a_overlap.py : (A4) foundation -- exact second-moment overlap profile for
# induced pseudoforest counts X_alpha on random d-regular graphs.
#  For each sampled d-regular graph (swap chain, seeded):
#    - enumerate all alpha*n-subsets A that induce a PSEUDOFOREST (DSU, per-
#      component excess <= 1); record masks (uint32, n<=18);
#    - X = count; joint pairs = X^2 (per-graph identity);
#    - overlap r histogram over all both-pf pairs (vectorized popcount);
#  Aggregates: ratio E[X^2]/E[X]^2 vs n; overlap mass profile vs hypergeometric
#  mean k^2/n and vs R900-A pigeonhole floor max(0,2*k/n-1)*n.
# Deterministic xorshift; JSON on stdout.
import json

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def sample_dregular(n, d, rng, swaps):
    # pairing model then swap chain
    stubs=list(range(n))*d
    for _ in range(200):  # rejection pairing attempts
        perm=stubs[:]
        for i in range(len(perm)-1,0,-1):
            j=rng.below(i+1); perm[i],perm[j]=perm[j],perm[i]
        ok=True; edges=[]
        used=set()
        for i in range(0,len(perm),2):
            a,b=perm[i],perm[i+1]
            if a==b: ok=False; break
            key=(min(a,b),max(a,b))
            if key in used: ok=False; break
            used.add(key); edges.append(key)
        if ok: break
    else:
        return None
    # swaps
    m=len(edges)
    for _ in range(swaps):
        i=rng.below(m); j=rng.below(m)
        if i==j: continue
        (a,b)=edges[i]; (c,dd)=edges[j]
        if len({a,b,c,dd})<4: continue
        n1=(min(a,c),max(a,c)); n2=(min(b,dd),max(b,dd))
        if a==c or b==dd: continue
        cur={edges[i],edges[j]}
        if n1 in cur or n2 in cur or n1 in edges or n2 in edges:
            if n1 in edges or n2 in edges: continue
        edges[i]=n1; edges[j]=n2
    return edges

def pf_subsets(n, edges, k, rng_order=False):
    # enumerate k-subsets inducing pseudoforest; return list of uint32 masks
    from itertools import combinations
    res=[]
    # adjacency bitmasks
    adj=[0]*n
    for (a,b) in edges:
        adj[a]|=1<<b; adj[b]|=1<<a
    deg=[bin(x).count('1') for x in adj]
    for comb in combinations(range(n),k):
        mask=0
        for v in comb: mask|=1<<v
        # induced subgraph pseudoforest: each component excess <= 1
        # quick: total edge count <= k necessary; then component check
        e=0
        for v in comb:
            e+=bin(adj[v]&mask).count('1')
        e//=2
        if e>k: continue
        # component-wise: DSU on comb with edge count per comp
        idx={v:i for i,v in enumerate(comb)}
        par=list(range(k)); ec=[0]*k
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        for v in comb:
            w=adj[v]&mask
            while w:
                lb=w&(-w); u=lb.bit_length()-1
                if u>v:
                    ri,rj=find(idx[v]),find(idx[u])
                    if ri!=rj: par[ri]=rj
                w^=lb
        ed={}
        sz={}
        for v in comb:
            r=find(idx[v]); sz[r]=sz.get(r,0)+1
            ed[r]=ed.get(r,0)+bin(adj[v]&mask).count('1')
        ok=all(ed[r]<=2*sz[r] for r in ed)
        if not ok: continue
        res.append(mask)
    return res

def popcount32(x):
    x=x-((x>>1)&0x55555555)
    x=(x&0x33333333)+((x>>2)&0x33333333)
    x=(x+(x>>4))&0x0F0F0F0F
    return (x*0x01010101)>>24 & 0x3F

def main():
    import numpy as np
    rng=Rng(20261115)
    out={}
    for (d, ns, alpha) in ((4,[12,14,16,18],2.0/3.0),(5,[12,14,16],0.62156)):
        for n in ns:
            if (n*d)%2: continue
            k=int(round(alpha*n))
            Xs=[]; hist={}
            graphs=0
            tries=0
            while graphs<8 and tries<40:
                tries+=1
                edges=sample_dregular(n,d,rng,swaps=200*d*n)
                if edges is None: continue
                masks=pf_subsets(n,edges,k)
                graphs+=1
                X=len(masks); Xs.append(X)
                if X==0: continue
                arr=np.array(masks,dtype=np.uint32)
                # overlap histogram over all ordered pairs (X^2)
                for m1 in arr:
                    ov=arr & m1
                    # popcount vectorized
                    v=ov.astype(np.uint64)
                    pc=np.zeros(len(v),dtype=np.int32)
                    t=v.copy()
                    for s in range(32):
                        pc += ((t>>np.uint64(s))&np.uint64(1)).astype(np.int32)
                    for r in pc.tolist():
                        hist[r]=hist.get(r,0)+1
            if graphs==0: continue
            EX=sum(Xs)/len(Xs)
            EX2=sum(x*x for x in Xs)/len(Xs)
            ratio=EX2/(EX*EX) if EX>0 else None
            tot=sum(hist.values())
            prof={str(r):hist[r]/tot for r in sorted(hist)} if tot else {}
            hmax=max(prof,key=lambda x:prof[x]) if prof else None
            hg=k*k/n
            r900=max(0.0,2.0*k/n-1.0)*n
            out[f'd{d}_n{n}']=dict(k=k,graphs=graphs,EX=EX,EX2=EX2,ratio=ratio,
                                   overlap_peak=int(hmax) if hmax is not None else None,
                                   hypergeom_mean=hg,r900_floor=r900,
                                   profile_top={str(r):round(prof[str(r)],5)
                                                for r in sorted(hist, key=lambda x:-hist[x])[:8]})
            print(f'd{d} n{n} k{k}: EX={EX:.1f} ratio={ratio}')
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
