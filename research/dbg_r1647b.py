
import sys
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
class Rng:
    def __init__(s,seed): s.s=np.random.default_rng(seed)
    def rint(s,n): return int(s.s.integers(n))
    def shuffle(s,a): return [int(x) for x in s.s.permutation(np.asarray(a))]
def cm_regular(n,d,rng,tries=200000):
    for attempt in range(tries):
        stubs=rng.shuffle([v for v in range(n) for _ in range(d)])
        es=set(); ok=True
        for i in range(0,len(stubs),2):
            u,v=stubs[i],stubs[i+1]
            if u==v or (min(u,v),max(u,v)) in es: ok=False; break
            es.add((min(u,v),max(u,v)))
        if ok: return es,attempt+1
    return None,tries
def swap_mix(es,n,d,rng,swaps):
    el=list(es)
    for _ in range(swaps):
        i=rng.rint(len(el)); j=rng.rint(len(el))
        if i==j: continue
        a,b=el[i]; c,e2=el[j]
        if len({a,b,c,e2})<4: continue
        if rng.rint(2)==0: c,e2=e2,c
        n1=(min(a,c),max(a,c)); n2=(min(b,e2),max(b,e2))
        if n1[0]==n1[1] or n2[0]==n2[1]: continue
        if n1 in es or n2 in es: continue
        es.discard((a,b)); es.discard((c,e2)); es.add(n1); es.add(n2)
        el=list(es)
    return es
rng=Rng(999)
for d,n in ((5,26),(6,24),(7,28)):
    es,att=cm_regular(n,d,rng)
    print("d=%d n=%d attempts=%s edges=%s"%(d,n,att,len(es) if es else None))
    if es is None: continue
    es2=swap_mix(set(es),n,d,rng,400)
    deg=[0]*n
    for (u,v) in es2: deg[u]+=1; deg[v]+=1
    print("   after mix edges=%d degrees=%s"%(len(es2),sorted(set(deg))))
