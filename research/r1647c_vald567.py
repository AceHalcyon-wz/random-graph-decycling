
import math, sys
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
class Rng:
    def __init__(s,seed): s.s=np.random.default_rng(seed)
    def rint(s,n): return int(s.s.integers(n))
    def shuffle(s,a): return [int(x) for x in s.s.permutation(np.asarray(a))]
def cm_regular(n,d,rng):
    for attempt in range(1000000):
        stubs=rng.shuffle([v for v in range(n) for _ in range(d)])
        es=set(); ok=True
        for i in range(0,len(stubs),2):
            u,v=stubs[i],stubs[i+1]
            if u==v or (min(u,v),max(u,v)) in es: ok=False; break
            es.add((min(u,v),max(u,v)))
        if ok: return es,attempt+1
    raise RuntimeError("fail")
def swap_mix(es,n,d,rng,swaps):
    el=list(es)
    for _ in range(swaps):
        i=rng.rint(len(el)); j=rng.rint(len(el))
        if i==j: continue
        a,b=el[i]; c,e=el[j]
        if len({a,b,c,e})<4: continue
        if rng.rint(2)==0: c,e=e,c
        n1=(min(a,c),max(a,c)); n2=(min(b,e),max(b,e))
        if n1[0]==n1[1] or n2[0]==n2[1]: continue
        if n1 in es or n2 in es: continue
        es.discard((a,b)); es.discard((c,e)); es.add(n1); es.add(n2)
        el=list(es)
    return es
def stats_f(n,d,s):
    e=d*n/2.0
    def P(j):
        r=1.0
        for i in range(j): r*=(s-i)/(n-i)
        return r
    p2,p3,p4=P(2),P(3),P(4)
    cherry=n*d*(d-1)/2.0; disj=e*(e-1)/2.0-cherry
    E1=e*p2; E2=E1+2*(cherry*p3+disj*p4)
    return E1,E2-E1*E1
B={3:0.24999,4:0.33333,5:0.37844,6:0.42262,7:0.46002}
print("== exact two-moment identity at d=3..7 (uniform-ish d-regular; 200 random k-sets/graph) ==")
for d,n,G in ((5,26,60),(5,36,40),(6,24,40),(6,30,30),(7,28,20),(7,34,12)):
    k=int(round((1-B[d])*n))
    E,V=stats_f(n,d,k); sd=math.sqrt(V)
    rng=Rng(7700000+n*97+d); allmu=[];allsd=[]
    for g in range(G):
        es,_=cm_regular(n,d,rng); es=swap_mix(es,n,d,rng,400)
        ed=list(es)
        vals=[]
        for _ in range(200):
            S=set(rng.shuffle(list(range(n)))[:k])
            vals.append(sum(1 for (u,v) in ed if u in S and v in S))
        mu=sum(vals)/len(vals); allmu.append(mu)
        allsd.append(math.sqrt(max(sum(x*x for x in vals)/len(vals)-mu*mu,0)))
    mu=sum(allmu)/len(allmu); sdm=sum(allsd)/len(allsd)
    print("d=%d n=%2d k=%2d G=%2d | meas %.4f/%.4f | exact %.4f/%.4f | ratios %.4f %.4f"%(d,n,k,G,mu,sdm,E,sd,mu/E,sdm/sd))
