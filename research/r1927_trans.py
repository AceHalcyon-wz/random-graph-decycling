# -*- coding: utf-8 -*-
# r1927: rho_div roots via first-order transition; identity phi(rho,rho,d*rho^2)=2phi1; curvature
import math, json, numpy as np
from scipy.special import gammaln as LG
from scipy.optimize import minimize_scalar, brentq
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
def fphi(d,rho,sig,xi,N=200000.0):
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
def best_xi(d,rho,sig,N=200000.0):
    lo,hi=xb(d,rho,sig)
    if hi<lo-1e-12: return None
    if hi-lo<=1e-12:
        v=fphi(d,rho,sig,0.5*(lo+hi),N); return None if v is None else (0.5*(lo+hi),v)
    f=lambda x:(lambda v:1e9 if v is None else -v)(fphi(d,rho,sig,x,N))
    r=minimize_scalar(f,bounds=(lo,hi),method='bounded',options=dict(xatol=1e-13))
    v=fphi(d,rho,sig,r.x,N); return None if v is None else (r.x,v)
def G(d,rho,sig,N=200000.0):
    b=best_xi(d,rho,sig,N)
    if b is None: return None
    return b[1]+rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho)), b[0]
def F(d,rho,sig,N=200000.0):
    g=G(d,rho,sig,N)
    if g is None: return None
    phi1=fphi(d,rho,1.0,0.0,N)
    return g[0]-Hb(rho)-2*phi1, g[1]
def local_max(d,rho,sig0,win=0.05,N=200000.0):
    lo=max(1e-9,sig0-win); hi=min(1.0,sig0+win)
    if lo>hi: return None
    xs=np.linspace(lo,hi,41); ys=[]
    for s in xs:
        v=F(d,rho,s,N); ys.append(-1e18 if v is None else v[0])
    i=int(np.argmax(ys))
    if i==0 or i==len(xs)-1: return None
    a,b=xs[max(0,i-1)],xs[min(len(xs)-1,i+1)]
    r=minimize_scalar(lambda s:-F(d,rho,s,N)[0],bounds=(a,b),method='bounded',options=dict(xatol=1e-14))
    v=F(d,rho,r.x,N); return (r.x,v[0],v[1]) if v is not None else None
out={}
print('=== identity phi(rho,rho,d*rho^2) - 2*phi1 at two N (should vanish like lnN/N) ===')
for d,rho in [(4,1/3.0),(4,0.2),(4,0.05),(3,0.25),(3,0.40),(5,0.20),(6,0.20)]:
    diffs=[]
    for N in (200000.0,2000000.0):
        diffs.append(fphi(d,rho,rho,d*rho*rho,N)-2.0*fphi(d,rho,1.0,0.0,N))
    print('  d=%d rho=%.4f  diff(N=2e5)=%.2e  diff(N=2e6)=%.2e'%(d,rho,diffs[0],diffs[1]),flush=True)
    out.setdefault('id','') and None
    out['id_%d_%.3f'%(d,rho)]=diffs
print('=== curvature |F\'\'| at sigma=rho vs machine profile (d=4,rho=1/3 machine 0.4467) ===')
for d,rho,mach in [(4,1/3.0,0.4467),(4,0.2,None),(3,0.25,None),(3,0.40,None)]:
    h=1e-4
    f0=F(d,rho,rho)[0]; fp=F(d,rho,rho+h)[0]; fm=F(d,rho,rho-h)[0]
    curv=(fp-2*f0+fm)/h**2
    print('  d=%d rho=%.4f F\'\'(rho)=%.5f |F\'\'|=%.5f  machine=%s'%(d,rho,curv,abs(curv),mach),flush=True)
    out['curv_%d_%.3f'%(d,rho)]=[f0,curv]
print('=== rho_div: root of high-branch rate ===')
for d,guess in [(4,0.366),(3,0.4135),(5,0.3166),(6,0.3094)]:
    def hb(rho):
        # find high-sigma local max by scanning from 0.99 downward and taking the largest sigma local max
        best=None
        xs=np.linspace(0.3,0.995,120)
        ys=[]
        for s in xs:
            v=F(d,rho,s); ys.append(-1e18 if v is None else v[0])
        for i in range(1,len(xs)-1):
            if ys[i]>ys[i-1] and ys[i]>=ys[i+1]:
                a,b=xs[i-1],xs[i+1]
                r=minimize_scalar(lambda s:-F(d,rho,s)[0],bounds=(a,b),method='bounded',options=dict(xatol=1e-13))
                vv=F(d,rho,r.x)
                if vv and r.x>max(2*rho,0.6):
                    if best is None or vv[0]>best[1]: best=(r.x,vv[0])
        return None if best is None else best
    try:
        root=brentq(lambda r: (hb(r) or (None,))[1] if hb(r) else 0.0, guess-0.05, guess+0.05, xtol=1e-6)
        hbr=hb(root)
        print('  d=%d rho_div=%.6f  sigma*_high=%.4f rate=%.2e'%(d,root,hbr[0],hbr[1]),flush=True)
        out['rhodiv_%d'%d]=dict(root=root,sig=hbr[0])
    except Exception as e:
        print('  d=%d root find failed: %s'%(d,e),flush=True)
json.dump(out,open('logs/r1927_trans.json','w'),indent=1,default=str)
print('done')
