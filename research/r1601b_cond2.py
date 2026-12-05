# -*- coding: utf-8 -*-
# r1601b_cond2.py : fixed-pair conditioning diagnostic, CORRECTED.
#  - A2 = R(5) + T(3)  => |A2| = 8 = k  (was 9, bug)
#  - pf criterion per component: e(comp) <= v(comp)  (was <= v+1, bug)
# n=12 d=4 k=8 r=5; swap chain from circulant; features exc(R), e(R).
# Deterministic xorshift; JSON stdout.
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

def analyse(edges, A1, A2, R):
    def pf_exact(vs):
        idx={v:i for i,v in enumerate(vs)}
        par=list(range(len(vs)))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        deg=[0]*len(vs); sz=[1]*len(vs)
        ne=0
        for (a,b) in edges:
            if a in idx and b in idx:
                ne+=1
                deg[idx[a]]+=1; deg[idx[b]]+=1
        for v in vs:
            pass
        # union pass
        for (a,b) in edges:
            if a in idx and b in idx:
                ra,rb=find(idx[a]),find(idx[b])
                if ra!=rb:
                    if sz[ra]<sz[rb]: ra,rb=rb,ra
                    par[rb]=ra; sz[ra]+=sz[rb]
        cdeg={}
        for v in vs:
            r2=find(idx[v]); cdeg[r2]=cdeg.get(r2,0)+deg[idx[v]]
        csz={}
        for v in vs:
            r2=find(idx[v]); csz[r2]=csz.get(r2,0)+1
        ok=all(cdeg[r2]<=2*csz[r2] for r2 in cdeg)
        return ok
    def estats(vs):
        idx={v for v in vs}
        e=sum(1 for (a,b) in edges if a in idx and b in idx)
        par={v:v for v in vs}
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        c=len(vs)
        for (a,b) in edges:
            if a in idx and b in idx:
                ra,rb=find(a),find(b)
                if ra!=rb: par[ra]=rb; c-=1
        return e,c
    pf1=pf_exact(A1); pf2=pf_exact(A2)
    eR,cR=estats(R)
    excR=eR-len(R)+cR
    return pf1,pf2,excR,eR,cR

def main():
    rng=Rng(20261122)
    n=12; d=4; k=8; r=5
    A1=set(range(8))
    R=set(range(5)); S={5,6,7}
    A2=R|{8,9,10}
    assert len(A1)==8 and len(A2)==8 and len(A1&A2)==5
    edges=circulant4(n)
    m=len(edges); eset=set(edges)
    MEAS=400000; SWAP=500
    cnt=dict(n=0,pf1=0,pf2=0,joint=0)
    byexc={}; byeR={}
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
        cnt['n']+=1; cnt['pf1']+=pf1; cnt['pf2']+=pf2
        if pf1 and pf2: cnt['joint']+=1
        for key,dic,raw in (('exc',byexc,excR),('eR',byeR,eR)):
            b=raw if raw<4 else 4
            d0=dic.setdefault(b,dict(n=0,pf1=0,pf2=0,joint=0))
            d0['n']+=1; d0['pf1']+=pf1; d0['pf2']+=pf2
            if pf1 and pf2: d0['joint']+=1
        if (it+1)%100000==0: print(it+1,cnt,flush=True)
    P1=cnt['pf1']/cnt['n']; P2=cnt['pf2']/cnt['n']; Pj=cnt['joint']/cnt['n']
    out=dict(params=dict(n=n,d=d,k=k,r=r,MEAS=MEAS,SWAP=SWAP),
             P1=P1,P2=P2,Pjoint=Pj,rho=Pj/(P1*P2),P2_given_pf1=cnt['joint']/max(1,cnt['pf1']))
    out['by_exc']={str(kk):dict(n=v['n'],P1=v['pf1']/v['n'],P2=v['pf2']/v['n'],
                  Pjoint=v['joint']/v['n'],P2_g_pf1=v['joint']/max(1,v['pf1']),
                  rho_bucket=(v['joint']/v['n'])/((v['pf1']/v['n'])*(v['pf2']/v['n'])) if v['pf1'] and v['pf2'] else None)
                  for kk,v in sorted(byexc.items())}
    out['by_eR']={str(kk):dict(n=v['n'],P1=v['pf1']/v['n'],P2=v['pf2']/v['n'],
                  Pjoint=v['joint']/v['n'],P2_g_pf1=v['joint']/max(1,v['pf1']),
                  rho_bucket=(v['joint']/v['n'])/((v['pf1']/v['n'])*(v['pf2']/v['n'])) if v['pf1'] and v['pf2'] else None)
                  for kk,v in sorted(byeR.items())}
    print('rho_fixedpair',out['rho'],'P1',P1,'P2',P2,'joint',cnt['joint'])
    for kk,v in out['by_exc'].items(): print('exc',kk,v)
    for kk,v in out['by_eR'].items(): print('eR',kk,v)
    print('JSON_BEGIN'); print(json.dumps(out,ensure_ascii=False)); print('JSON_END')

if __name__=='__main__':
    main()
