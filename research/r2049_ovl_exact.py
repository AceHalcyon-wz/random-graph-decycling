# -*- coding: utf-8 -*-
# r2049_ovl_exact.py : 小 n 精确重叠剖面（简单图侧，raw 与 pf 两族）
import sys,json,itertools,time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,r'D:/Users/15272/Desktop/AI4MATH/research')
from r2042_simple_exact import iter_regular
from math import comb
def pf_ok(adj,A):
    la=A; par={v:v for v in la}
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for v in la:
        nb=adj[v]
        for w in la:
            if nb>>w&1:
                ra=find(v); rb=find(w)
                if ra!=rb: par[rb]=ra
    cnt={}; ec={}
    for v in la: r=find(v); cnt[r]=cnt.get(r,0)+1
    for v in la:
        nb=adj[v]; c=0
        for w in la: c+=(nb>>w&1)
        r=find(v); ec[r]=ec.get(r,0)+c
    return all(ec[r]//2==cnt[r] for r in cnt)
def run(n,d):
    k=n*d//(2*d-2)
    subs=[(A,sum(1<<v for v in A)) for A in itertools.combinations(range(n),k)]
    G=0; SR={}; SP={}; E1R=0; E1P=0; t0=time.time()
    for adj in iter_regular(n,d):
        G+=1
        rawA=[]; pfA=[]
        for (A,m) in subs:
            e=0
            for v in A: e+=(adj[v]&m).bit_count()
            e//=2
            if e==k:
                rawA.append(m); 
                if pf_ok(adj,A): pfA.append(m)
        E1R+=len(rawA); E1P+=len(pfA)
        for i in range(len(rawA)):
            mi=rawA[i]
            for j in range(len(rawA)):
                s=(mi&rawA[j]).bit_count()
                SR[s]=SR.get(s,0)+1
        for i in range(len(pfA)):
            mi=pfA[i]
            for j in range(len(pfA)):
                s=(mi&pfA[j]).bit_count()
                SP[s]=SP.get(s,0)+1
    out={}
    for tag,S,E1 in (('raw',SR,E1R),('pf',SP,E1P)):
        EX=E1/G
        prof={s:S.get(s,0)/G for s in range(2*k-n,k+1)}
        tot=sum(prof.values())
        out[tag]=dict(EX=EX,EX2=tot,ratio=tot/(EX*EX),prof=prof,
                      contrib={s:prof[s]/(EX*EX)-(comb(k,s)*comb(n-k,k-s)/comb(n,k)) for s in prof},
                      w={s:comb(k,s)*comb(n-k,k-s)/comb(n,k) for s in prof})
    out.update(n=n,d=d,k=k,G=G,secs=time.time()-t0)
    return out
res=[]
for (n,d) in [(8,3),(9,4)]:
    o=run(n,d); res.append(o)
    print('n=%d d=%d G=%d secs=%.1f'%(n,d,o['G'],o['secs']))
    for tag in ('raw','pf'):
        print(' ',tag,'EX=%.10f ratio=%.10f'%(o[tag]['EX'],o[tag]['ratio']))
        for s in sorted(o[tag]['prof']):
            print('    s=%d prof=%.8f w=%.8f contrib=%+.8f'%(s,o[tag]['prof'][s],o[tag]['w'][s],o[tag]['contrib'][s]))
json.dump(res,open(r'D:/Users/15272/Desktop/AI4MATH/logs/r2049_ovl.json','w'))
