# -*- coding: utf-8 -*-
import sys, json, math, itertools, time
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')

def all_matchings(n):
    items=list(range(n))
    def rec(lst):
        if not lst:
            yield ()
            return
        a=lst[0]
        for i in range(1,len(lst)):
            b=lst[i]
            rest=lst[1:i]+lst[i+1:]
            for m in rec(rest):
                yield ((a,b),)+m
    return list(rec(items))

def qvecs(k,d):
    # all q with sum 2k, 0<=q<=d
    out=[]
    def rec(pref,rem,left):
        if left==0:
            if rem==0: out.append(tuple(pref))
            return
        for v in range(0,min(d,rem)+1):
            if rem-v<= (left-1)*d:
                rec(pref+[v],rem-v,left-1)
    rec([],2*k,k)
    return out

def run(k,d):
    MAT=all_matchings(2*k)
    res=[]
    for q in qvecs(k,d):
        stubs=[]
        for a,qa in enumerate(q):
            stubs.extend([a]*qa)
        chosen=[mat for mat in MAT]
        npf=0; sL=0; sD=0; sLD=0
        for m in MAT:
            cnt=Counter()
            for (i,j) in m:
                a,b=stubs[i],stubs[j]
                if a>b: a,b=b,a
                cnt[(a,b)]+=1
            parent=list(range(k)); sz=[1]*k; ec=[0]*k
            def find(x):
                while parent[x]!=x:
                    parent[x]=parent[parent[x]]
                    x=parent[x]
                return x
            for (a,b),c in cnt.items():
                ra,rb=find(a),find(b)
                if ra!=rb:
                    parent[ra]=rb; sz[rb]+=sz[ra]; ec[rb]+=ec[ra]; sz[ra]=0; ec[ra]=0
                root=find(a)
                ec[root]+=c
            ok=all(ec[i]==sz[i] for i in range(k) if sz[i]>0)
            if ok:
                npf+=1
                L=sum(c for (a,b),c in cnt.items() if a==b)
                D=sum(1 for (a,b),c in cnt.items() if a!=b and c>=2)
                sL+=L; sD+=D; sLD+=L+D
        w=1
        for qa in q: w*= math.comb(d,qa)
        res.append(dict(q=list(q),w=w,ntot=len(MAT),npf=npf,
                        ELpf=(sL/npf if npf else None),EDpf=(sD/npf if npf else None),
                        ELDpf=(sLD/npf if npf else None)))
    # exact pf-conditioned law
    tot=sum(r['w']*r['npf'] for r in res)
    hist=[0.0]*(d+1)
    for r in res:
        p=r['w']*r['npf']/tot
        for u,c in enumerate(Counter([d-x for x in r['q']]).items()):
            pass
        # accumulate per-vertex u histogram weighted by p * count / k
        for x in r['q']:
            hist[d-x]+=p*1.0/k
    ELD=sum(r['w']*r['npf']*r['ELDpf'] for r in res if r['ELDpf'] is not None)/tot
    EL=sum(r['w']*r['npf']*r['ELpf'] for r in res if r['ELpf'] is not None)/tot
    ED=sum(r['w']*r['npf']*r['EDpf'] for r in res if r['EDpf'] is not None)/tot
    return dict(k=k,d=d,nq=len(res),nmatch=len(MAT),hist_u=hist,EL=EL,ED=ED,ELD=ELD,detail=res)

out={}
for (k,d) in [(4,4),(5,4),(6,4),(3,3),(4,3),(5,3),(6,3)]:
    t=time.time(); r=run(k,d); r['sec']=time.time()-t
    out['%d_%d'%(d,k)]=r
    print('d=%d k=%d nq=%d nmatch=%d  hist_u=%s  ELD=%.6f EL=%.6f ED=%.6f  (%.1fs)'%(
        d,k,r['nq'],r['nmatch'],[round(x,6) for x in r['hist_u']],r['ELD'],r['EL'],r['ED'],r['sec']))
json.dump(out,open('logs/r1852_exact.json','w'),ensure_ascii=False,indent=1)
print('saved logs/r1852_exact.json')
