# -*- coding: utf-8 -*-
import sys, math, random, time, json
sys.stdout.reconfigure(encoding='utf-8')
def pi_est(n,d,ns,seed):
    rng=random.Random(seed); L=n*d; sim=0
    for _ in range(ns):
        stub=list(range(n))*d; rng.shuffle(stub)
        seen=set(); ok=True
        for i in range(0,L,2):
            u=stub[i]; v=stub[i+1]
            if u==v: ok=False; break
            key=(u*n+v) if u<v else (v*n+u)
            if key in seen: ok=False; break
            seen.add(key)
        if ok: sim+=1
    return sim/ns
if __name__=='__main__':
    t0=time.time(); out={}
    for (d,n) in [(4,30),(4,36),(4,42),(4,48),(4,54),(4,60),(4,12),(3,28),(3,44),(3,52),(3,60)]:
        ns=1200000
        p=pi_est(n,d,ns,987654+n*7+d); out['%d_%d'%(d,n)]=p
        lamCM=n*(d*(d-1)/2)/(d*n-1)+n*(n-1)/2*2*(d*(d-1)/2)**2/((d*n-1)*(d*n-3))
        print('d=%d n=%2d pi=%.6f +-%.6f  e^-lamCM=%.6f ratio=%.4f  t=%.0fs'%(d,n,p,math.sqrt(p*(1-p)/ns),math.exp(-lamCM),p/math.exp(-lamCM),time.time()-t0))
        sys.stdout.flush()
    json.dump(out,open('logs/r1834_pi.json','w'),indent=1); print('DONE')
