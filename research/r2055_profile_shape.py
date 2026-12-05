# -*- coding: utf-8 -*-
"""R1696 (e): shape of the carrier-length profile at large n (exact closed form)."""
import sys, json, math
from math import log, exp
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def prof(d,n):
    k=int(round(n*d/(2*d-2)))
    lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E); return k,[e/tot for e in E],lnE
for d,ns in ((4,[240,720,2880]),(3,[200,800])):
    for n in ns:
        k,sh,lnE=prof(d,n)
        s2=sum(x*x for x in sh)
        # cumulative mass
        cum=0.0; half=None; dec=None
        for i,x in enumerate(sh):
            cum+=x
            if half is None and cum>0.5: half=3+i
            if dec is None and x<0.5*sh[0]: dec=3+i
        idxs=[0,7,27,97,297,697,997,len(sh)-1]
        idxs=[i for i in idxs if i<len(sh)]
        print('d=%d n=%d k=%d neff=%.1f half=%.1f drop2=%.1f'%(d,n,k,1/s2,half or -1,dec or -1))
        print('   l  : '+' '.join('%8d'%(3+i) for i in idxs))
        print('   sh : '+' '.join('%8.2e'%sh[i] for i in idxs))
        print('   ln : '+' '.join('%8.3f'%lnE[i] for i in idxs))
