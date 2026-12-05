# -*- coding: utf-8 -*-
import sys, math
from math import log, sqrt, lgamma
sys.stdout.reconfigure(encoding='utf-8')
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
    zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
    pts=[]
    for n in ns:
        k=int(round(n*d/(2*d-2))); dm=d*n-2*k
        lndbld=lgamma(d*n+1)-(d*n/2.0)*log(2.0)-lgamma(d*n/2.0+1)
        lnP=lnC(n,k)+lgamma(dm+1)-lndbld+lgamma(k+1)
        # series asymptote: [z^k]U ~ A zinf^{-k}/k  => subtract -k ln zinf and + ln k
        Q=lnP-k*log(zinf)+log(k)-cd_exact(d)*n
        pts.append((n,Q))
    a,b,rms,mx=fit2([p[0] for p in pts],[p[1] for p in pts])
    print('d=%d: residual power a_agg(fit)=%+.4f rms %.5f  (const b=%.3f)  Q series:'%(d,a,rms,b), ' '.join('%.3f'%p[1] for p in pts))
