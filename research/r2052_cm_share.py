# -*- coding: utf-8 -*-
"""R1696 (b): fast CM share law (single-sum Lagrange closed form)."""
import sys, json, math
from math import log, exp
from math import lgamma, comb
sys.stdout.reconfigure(encoding='utf-8')
def lfact(x): return lgamma(x+1.0)
def logcomb(n,k):
    if k<0 or k>n: return -1e18
    return lfact(n)-lfact(k)-lfact(n-k)
def log_dbld(m): return lfact(m)-(m//2)*log(2.0)-lfact(m//2)
def ln_E(k,d,n,L):
    s=k-L
    if s<0: return -1e18
    m=L*(d-2)
    # sum_a C(m,a)(a/s) d^s C((d-1)s, s-a)
    if s==0:
        inner=1.0  # a=0 gives 1
        li=0.0
    else:
        terms=[]
        for a in range(1,min(m,s)+1):
            t=(logcomb(m,a)+log(a)-log(s)+s*log(d)+logcomb((d-1)*s,s-a))
            terms.append(t)
        mx=max(terms); li=mx+log(sum(exp(t-mx) for t in terms))
        inner=None
    lnN = logcomb(n,L)+lfact(L-1)-log(2.0)
    v = lnN + logcomb(n-L,s) + lfact((d-2)*k) - log_dbld(d*n) + lfact(s) + L*log(d*(d-1)) + li
    return v
def table(d,ns):
    rows=[]
    for n in ns:
        kk=n*d/(2*d-2)
        if abs(kk-round(kk))>1e-9: continue
        k=int(round(kk))
        lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
        mx=max(lnE)
        E=[exp(x-mx) for x in lnE]
        tot=sum(E)
        sh=[e/tot for e in E]
        s2=sum(x*x for x in sh)
        rows.append(dict(n=n,k=k,lnEX=mx+log(tot),s2=s2,neff=1/s2,sh=sh))
        print('d=%d n=%4d k=%5d lnEX1=%9.4f share3=%.6f share4=%.6f share5=%.6f sum2=%.6f neff=%.3f'%(
            d,n,k,mx+log(tot),sh[0],sh[1] if len(sh)>1 else 0,sh[2] if len(sh)>2 else 0,s2,1/s2))
    return rows
out={}
ns4=[12,15,18,21,24,27,30,33,36,39,45,48,60,72,90,120,180,240,360,480,720,960,1440]
ns3=[12,16,20,24,28,32,40,48,60,80,100,120,160,200,240,320,400]
for d,ns in ((4,ns4),(3,ns3)):
    out[d]=table(d,ns)
json.dump({str(k):v for k,v in out.items()},open('logs/r2052_cm_share.json','w'))
