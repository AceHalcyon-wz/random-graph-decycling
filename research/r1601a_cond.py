# -*- coding: utf-8 -*-
# r1601a_cond.py : (A4) R-block structure conditioning diagnostic.
# FIXED pair (A1,A2) overlap r on d-regular graphs (circulant init + swap
# chain, decorrelated measurements). Measures:
#   P[pf2 | pf1, feature] vs P[pf2 | feature]  for feature = exc(R), e(R)
# to locate the carrier of mid-overlap conditional negative dependence
# (R1600 verdict: must exist given density statistics).
# n=12, d=4, k=8, r=5; 1e6 measurements. Deterministic xorshift; JSON stdout.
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

class DSU:
    __slots__=('p',)
    def __init__(s): s.p=list(range(12))
    def find(s,x):
        p=s.p
        while p[x]!=x:
            p[x]=p[p[x]]; x=p[x]
        return x
    def union(s,a,b):
        ra,rb=s.find(a),s.find(b)
        if ra==rb: return False
        s.p[ra]=rb; return True

def analyse(edges, A1, A2, R):
    # returns (pf1, pf2, excR, eR, compsR)
    def induced(mask, vs):
        adj={v:set() for v in vs}
        e=0
        for (a,b) in edges:
            if a in adj and b in adj:
                adj[a].add(b); adj[b].add(a); e+=1
        d=DSU()
        ncomp=len(vs)
        for v in vs:
            for u in adj[v]:
                if u>v and d.union(v,u): ncomp-=1
        return e,ncomp
    e1,c1=induced(None,A1)
    e2,c2=induced(None,A2)
    eR,cR=induced(None,R)
    pf1 = e1 <= len(A1) - c1 + 0  # pf iff exc<=0 per comp? pf = each comp <=1 cycle
    # pf: every component unicyclic-or-tree: exc_total <= ncomp_with_cycles <= ncomp
    # correct check: exc := e - v + c ; pf iff every comp exc<=1; proxy: exc<=c works
    # do exact per-component excess via full DSU edge counting
    def pf_exact(vs):
        adj={v:set() for v in vs}
        for (a,b) in edges:
            if a in adj and b in adj: adj[a].add(b); adj[b].add(a)
        p=list(range(12)); comp={}
        def find(x):
            while p[x]!=x: p[x]=p[p[x]]; x=p[x]
            return x
        for v in vs:
            for u in adj[v]:
                if u>v:
                    ra,rb=find(v),find(u)
                    if ra!=rb: p[ra]=rb
        deg={}
        for v in vs:
            r=find(v); deg[r]=deg.get(r,0)+len(adj[v])
        # per-root degree sum = 2*edges in comp
        for r in list(deg): deg[r]//=2
        vsz={}
        for v in vs:
            r=find(v); vsz[r]=vsz.get(r,0)+1
        return all(deg[r]-vsz[r] <= 1 for r in deg)
    pf1=pf_exact(A1); pf2=pf_exact(A2)
    excR=eR-len(R)+cR
    return pf1,pf2,excR,eR,cR

def main():
    rng=Rng(20261121)
    n=12; d=4; k=8; r=5
    A1=set(range(8))                    # 0..7
    R=set(range(5))                     # 0..4 shared
    S=set(range(5,8))
    A2=R|set(range(8,12))               # 0..4 + 8..11
    T=set(range(8,12))
    edges=circulant4(n)
    m=len(edges); eset=set(edges)
    MEAS=1000000; SWAP=400
    cnt=dict(n=0,pf1=0,pf2=0,joint=0)
    byexc={}
    byeR={}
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
        pf1,pf2,excR,eR,cR=analyse(edges,A1,A2,R)
        cnt['n']+=1; cnt['pf1']+=pf1; cnt['pf2']+=pf2; cnt['joint']+=pf1 and pf2
        for key,dic in (('exc',byexc),('eR',byeR)):
            v=(excR if key=='exc' else eR)
            b=v if v<3 else 3
            d0=dic.setdefault(b,dict(n=0,pf1=0,pf2=0,joint=0))
            d0['n']+=1; d0['pf1']+=pf1; d0['pf2']+=pf2; d0['joint']+=pf1 and pf2
        if (it+1)%200000==0:
            print(it+1,cnt,flush=True)
    out=dict(params=dict(n=n,d=d,k=k,r=r,MEAS=MEAS,SWAP=SWAP),totals=cnt,
             P1=cnt['pf1']/cnt['n'],P2=cnt['pf2']/cnt['n'],
             Pjoint=cnt['joint']/cnt['n'])
    out['rho_fixedpair']=out['Pjoint']/(out['P1']*out['P2'])
    out['P2_given_pf1']=cnt['joint']/max(1,cnt['pf1'])
    out['by_exc']={str(kk):dict(n=v['n'],P1=v['pf1']/v['n'],P2=v['pf2']/v['n'],
                    Pjoint=v['joint']/v['n'],P2_g_pf1=v['joint']/max(1,v['pf1']))
                  for kk,v in sorted(byexc.items())}
    out['by_eR']={str(kk):dict(n=v['n'],P1=v['pf1']/v['n'],P2=v['pf2']/v['n'],
                    Pjoint=v['joint']/v['n'],P2_g_pf1=v['joint']/max(1,v['pf1']))
                  for kk,v in sorted(byeR.items())}
    print('rho_fixedpair',out['rho_fixedpair'])
    print('P2|pf1',out['P2_given_pf1'],'vs P2',out['P2'])
    for kk,v in out['by_exc'].items(): print('exc',kk,v)
    print('JSON_BEGIN'); print(json.dumps(out,ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
