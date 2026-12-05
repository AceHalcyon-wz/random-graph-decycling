# -*- coding: utf-8 -*-
# r1927d: fine scan: birth of high-overlap branch and root of its rate (rho_div)
import math, json, numpy as np
from scipy.special import gammaln as LG
from scipy.optimize import minimize_scalar, brentq
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
NSC=1000000.0
def fphi(d,rho,sig,xi,N=NSC):
    nu1=rho*(1-sig); nu2=sig*rho; nu3=nu1; nu4=1-rho*(2-sig)
    if nu1<-1e-15 or nu2<-1e-15 or nu4<-1e-15: return None
    N1,N2,N3,N4=d*nu1*N,d*nu2*N,d*nu3*N,d*nu4*N
    e13=xi*N; e14=N1-e13; e34=N3-e13; e24=N2; e44=(N4-e14-e24-e34)/2.0
    if min(e13,e14,e34,e44)<-1e-9*N: return None
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(e13+1.0)-LG(e14+1.0)-LG(e24+1.0)-LG(e34+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    M=d*N
    tot=LG(M+1.0)-(M/2.0)*math.log(2.0)-LG(M/2.0+1.0)
    return (lc-tot)/N
def xb(d,rho,sig): return max(0.0,d*(4*rho-2*sig*rho-1)/2.0), d*rho*(1-sig)
def best_xi(d,rho,sig):
    lo,hi=xb(d,rho,sig)
    if hi<lo-1e-12: return None
    if hi-lo<=1e-12:
        v=fphi(d,rho,sig,0.5*(lo+hi)); return None if v is None else (0.5*(lo+hi),v)
    f=lambda x:(lambda v:1e9 if v is None else -v)(fphi(d,rho,sig,x))
    r=minimize_scalar(f,bounds=(lo,hi),method='bounded',options=dict(xatol=1e-14))
    v=fphi(d,rho,sig,r.x); return None if v is None else (r.x,v)
PH1={}
def phi1(d,rho):
    k=(d,round(rho,10))
    if k not in PH1: PH1[k]=fphi(d,rho,1.0,0.0)
    return PH1[k]
def F(d,rho,sig):
    b=best_xi(d,rho,sig)
    if b is None: return None
    if sig>=1.0-1e-15: g=b[1]
    else: g=b[1]+rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho))
    return g-Hb(rho)-2.0*phi1(d,rho), b[0]
def maxima(d,rho,npts=110):
    lo=max(1e-9,(2*rho-1)/rho+1e-9)
    a=rho+0.008 if rho+0.008>lo else lo
    if a>=1.0-1e-12: return []
    xs=np.linspace(a,1.0,npts); ys=[]
    for s in xs:
        v=F(d,rho,s); ys.append(-1e18 if v is None else v[0])
    res=[]
    for i in range(1,len(xs)-1):
        if ys[i]>=ys[i-1] and ys[i]>=ys[i+1]:
            r=minimize_scalar(lambda s:-F(d,rho,s)[0],bounds=(xs[i-1],xs[i+1]),method='bounded',options=dict(xatol=1e-14))
            v=F(d,rho,r.x)
            if v: res.append((r.x,v[0],v[1]))
    return res
out={}
print('=== d=4 fine: all local maxima above sigma=rho+0.008 ===')
for rho in np.arange(0.3640,0.36701,0.0002):
    ms=maxima(4,float(rho))
    print('  rho=%.4f typ=%.2e maxima: %s'%(rho,F(4,rho,rho)[0],', '.join('(s=%.4f r=%.2e)'%(m[0],m[1]) for m in ms) or 'none'),flush=True)
print('=== birth & root per d ===')
for d,g0 in [(3,0.4145),(4,0.3660),(5,0.3310),(6,0.3090)]:
    grid=np.arange(g0-0.010,g0+0.011,0.0005)
    birth=None; root=None
    for rho in grid:
        ms=[m for m in maxima(d,float(rho)) if m[1]>-1e-9]
        hi=max(ms,key=lambda t:t[1]) if ms else None
        if hi is not None and birth is None: birth=float(rho)
        if hi is not None and hi[1]>=0 and root is None: root=float(rho)
        print('  d=%d rho=%.4f best-high: %s'%(d,rho,('s=%.4f rate=%.3e xi=%.4f'%(hi[0],hi[1],hi[2])) if hi else 'none'),flush=True)
    # refine root by bisection on (birth, birth+step)
    if root is not None:
        a=root-0.0006; b=root+0.0002
        def hr(r):
            ms=[m for m in maxima(d,float(r)) if m[1]>-1e-9]
            return max([m[1] for m in ms]) if ms else -1.0
        try:
            rr=brentq(hr,a,b,xtol=1e-6)
        except Exception as ex:
            rr=None; print('  bisect fail',ex)
    else:
        rr=None
    print('  >>> d=%d birth~%.4f root~%s'%(d,birth if birth else -1,('%.6f'%rr) if rr else 'na'),flush=True)
    if rr:
        ms=[m for m in maxima(d,rr) if m[1]>-1e-9]; hi=max(ms,key=lambda t:t[1])
        out['d%d'%d]=dict(rhodiv=rr,birth=birth,sigma=hi[0],xi=hi[2],rate=hi[1],typ=F(d,rr,rr)[0],jump=hi[0]-rr)
json.dump(out,open('logs/r1927d_trans.json','w'),indent=1,default=str)
print('done')
