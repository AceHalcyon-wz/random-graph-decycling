# -*- coding: utf-8 -*-
import sys, math
from math import log, exp, sqrt, lgamma
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def allpt(d,n):
    k=int(round(n*d/(2*d-2)))
    lnE=[ln_E(k,d,n,L) for L in range(3,k+1)]
    mx=max(lnE); E=[exp(x-mx) for x in lnE]; tot=sum(E)
    return k,lnE,mx+log(tot),E
def cd_exact(d):
    rho=d/(2.0*d-2); zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
    H=-rho*log(rho)-(1-rho)*log(1-rho)
    return H+(d-2)*rho*log((d-2)*rho)+rho*log(rho)-(d/2.0)*log(d)+rho*log(1.0/zinf)
def fit2(ns,ys):
    m=len(ns); an=sum(ns)/m; ay=sum(ys)/m
    sxx=sum((n-an)**2 for n in ns); sxy=sum((n-an)*(y-ay) for n,y in zip(ns,ys))
    c=sxy/sxx; b=ay-c*an
    res=[y-(c*n+b) for n,y in zip(ns,ys)]
    return c,b,sqrt(sum(r*r for r in res)/m),max(abs(r) for r in res)
def lnC(n,k): return lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)
for d,ns in ((4,[120,180,240,360,480,720,960,1440,2160,2880]),(3,[120,160,200,240,320,400,480,640,800]),
             (5,[120,160,200,240,320,400,480,640,800]),(6,[120,160,200,240,320,400,480,640,800])):
    rows=[allpt(d,n) for n in ns]
    print('=== d=%d c_d=%.6f ==='%(d,cd_exact(d)))
    ys=[r[2] for r in rows]
    c,b,rms,mx=fit2(ns,[y+0.5*log(n) for n,y in zip(ns,ys)])
    print('  agg a=1/2 pinned : c=%.6f (%+.2e) b=%.4f rms=%.5f max=%.5f'%(c,c-cd_exact(d),b,rms,mx))
    for L in (3,4,5,6,8):
        if L-3>=len(rows[0][1]): continue
        ys2=[r[1][L-3] for r in rows]
        c,b,rms,mx=fit2(ns,[y+1.0*log(n) for n,y in zip(ns,ys2)])
        print('  l=%d a=1 pinned  : c=%.6f (%+.2e) b=%.4f rms=%.5f max=%.5f'%(L,c,c-cd_exact(d),b,rms,mx))
    res=[]
    for n in ns:
        k=int(round(n*d/(2*d-2))); dm=d*n-2*k
        lnP=lnC(n,k)+lgamma(dm+1)-(0.5*(lgamma(d*n+1)-d*n*log(2.0)-lgamma(d*n/2.0+1)))+lgamma(k+1)-cd_exact(d)*n
        res.append((n,lnP))
    a,b,rms,mx=fit2([r[0] for r in res],[r[1] for r in res])
    print('  prefactor P(n)   : p=%+.4f (rms %.5f)  -> 1-p=%.4f'%(a,rms,1-a))
