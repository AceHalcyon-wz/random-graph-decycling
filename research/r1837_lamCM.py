# -*- coding: utf-8 -*-
import sys, math, random
sys.stdout.reconfigure(encoding='utf-8')
def mc(n,d,ns,seed):
    rng=random.Random(seed); N=n*d; L=0.0; D=0.0
    for _ in range(ns):
        stub=list(range(n))*d; rng.shuffle(stub)
        seen=set()
        for i in range(0,N,2):
            u=stub[i]; v=stub[i+1]
            if u==v: L+=1
            else:
                key=(u*n+v) if u<v else (v*n+u)
                if key in seen: D+=1
                else: seen.add(key)
    return L/ns, D/ns
for (n,d) in ((30,4),(12,4)):
    N=n*d; exL=n*(d*(d-1)/2)/(N-1); exD=(n*(n-1)/2)*(d*(d-1)/2)**2*2/((N-1)*(N-3))
    t=mc(n,d,1000000,31415)
    print('n=%d d=%d  loops %.4f (exact %.4f)  dbl %.4f (exact %.4f)  sum %.4f (exact %.4f)'%(n,d,t[0],exL,t[1],exD,t[0]+t[1],exL+exD))
