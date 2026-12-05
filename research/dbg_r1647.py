
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
class Rng:
    def __init__(s,seed): s.s=np.random.default_rng(seed)
    def rint(s,n): return int(s.s.integers(n))
    def shuffle(s,a): return [int(x) for x in s.s.permutation(np.asarray(a))]
def cm_regular(n,d,rng):
    for attempt in range(2000):
        stubs=rng.shuffle([v for v in range(n) for _ in range(d)])
        es=set(); ok=True
        for i in range(0,len(stubs),2):
            u,v=stubs[i],stubs[i+1]
            if u==v or (min(u,v),max(u,v)) in es: ok=False; break
            es.add((min(u,v),max(u,v)))
        if ok: return es
    raise RuntimeError("fail")
rng=Rng(12345)
es=cm_regular(26,5,rng)
deg=[0]*26
for (u,v) in es: deg[u]+=1; deg[v]+=1
print("edges",len(es),"degrees set",sorted(set(deg)))
# exact mean edges in random 16-set
n=26;k=16
tot=0; T=2000
for _ in range(T):
    S=set(rng.shuffle(list(range(n)))[:k])
    tot+=sum(1 for (u,v) in es if u in S and v in S)
print("MC mean e(S)",tot/T,"exact",len(es)*k*(k-1)/(n*(n-1)))
