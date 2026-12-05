# -*- coding: utf-8 -*-
# measure noBB AB bad-event rate with the SAME convention as the sampler (count each repeat beyond the first)
import sys, math, random, json
sys.stdout.reconfigure(encoding='utf-8')
def ab_rate(n,d,ns,seed):
    k=(d*n)//(2*d-2); m=n-k; dk=d*k; dm=d*m
    rng=random.Random(seed); tot=0
    A=list(range(dk))
    for _ in range(ns):
        ch=rng.sample(A,dm)      # A-stubs used by injection (B-stub i -> ch[i])
        cnt={}
        for i in range(dm):
            b=i//d; a=ch[i]//d
            key=b*k+a
            c=cnt.get(key,0)+1
            if c>=2: tot+=1
            cnt[key]=c
    return tot/ns
for (d,n) in ((4,30),(4,42),(4,48),(4,60),(3,36),(3,52)):
    r=ab_rate(n,d,300000,555+n)
    print('d=%d n=%2d  lamAB_noBB(meas,sum-conv)=%.4f'%(d,n,r))
