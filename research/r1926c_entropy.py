# -*- coding: utf-8 -*-
# r1926c: corrected entropy functional; rate(rho)=max_sigma[H_pair+phi]-H(rho)-2*phi1; rho_div roots
import math, json, numpy as np
from scipy.special import gammaln as LG
from scipy.optimize import minimize_scalar, brentq
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
NF=200000.0
def fphi(d,rho,sig,xi,N=NF):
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
    r=minimize_scalar(f,bounds=(lo,hi),method='bounded',options=dict(xatol=1e-13))
    v=fphi(d,rho,sig,r.x); return None if v is None else (r.x,v)
def G(d,rho,sig):
    b=best_xi(d,rho,sig)
    if b is None: return None
    return b[1]+rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho)), b[0]
def rate_and_saddle(d,rho,ngrid=600):
    a=max(1e-9,(2*rho-1)/rho+1e-9)
    grid=np.linspace(a,1.0,ngrid); vals=[]
    for s in grid:
        g=G(d,rho,s); vals.append(-1e18 if g is None else g[0])
    i=int(np.argmax(vals)); lo=grid[max(0,i-2)]; hi=grid[min(ngrid-1,i+2)]
    r=minimize_scalar(lambda s:-G(d,rho,s)[0],bounds=(lo,hi),method='bounded',options=dict(xatol=1e-14))
    Gs,xi=G(d,rho,r.x); phi1=fphi(d,rho,1.0,0.0)
    return r.x,Gs-Hb(rho)-2*phi1,xi,phi1
def exact_rate(d,rho,n):
    from scipy.special import gammaln as L2
    m=int(round(rho*n))
    tot=L2(d*n+1.0)-(d*n/2.0)*math.log(2.0)-L2(d*n/2.0+1.0)
    lnC=lambda a,b: L2(a+1.0)-L2(b+1.0)-L2(a-b+1.0)
    logs=[]
    for s in range(max(0,2*m-n),m+1):
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        if N4<0: continue
        need=N1+N2+N3-N4; xlo=max(0,-(-need//2)); xhi=min(N1,N3)
        if xhi<xlo: continue
        x=np.arange(xlo,xhi+1,dtype=np.float64); e44=(N4-N1-N2-N3+2*x)/2.0
        lc=(L2(N1+1.0)+L2(N2+1.0)+L2(N3+1.0)+L2(N4+1.0)-L2(x+1.0)-L2(N1-x+1.0)-L2(N2+1.0)-L2(N3-x+1.0)-(e44*math.log(2.0)+L2(e44+1.0)))
        mx=lc.max(); lcx=mx+math.log(np.exp(lc-mx).sum())
        logs.append(lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)+lcx-tot)
    logs=np.array(logs); mx=logs.max(); lnEX2=mx+math.log(np.exp(logs-mx).sum())
    s=m; N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc=L2(N2+1.0)+L2(N4+1.0)-L2(N2+1.0)-(e44*math.log(2.0)+L2(e44+1.0))
    lnEX=lnC(n,m)+lc-tot
    return lnEX2-2.0*lnEX
out={}
print('=== rate(rho) analytic vs exact (ln ratio/n) ===')
for d,rhos in [(4,[0.05,0.10,0.20,0.30,1/3.0,0.35,0.36,0.365,0.367,0.37,0.38]),(3,[0.10,0.20,0.25,0.30,0.35,0.40,0.42,0.44]),(5,[0.20,0.30,0.35,0.375]),(6,[0.20,0.30,0.35,0.40])]:
    for rho in rhos:
        sig,rate,xi,phi1=rate_and_saddle(d,rho)
        ex=[exact_rate(d,rho,n)/n for n in (2000,4000)]
        print('d=%d rho=%.4f sig*=%.4f xi*=%.4f rate=%+.6f exact/n=%s'%(d,rho,sig,xi,rate,['%+.6f'%v for v in ex]),flush=True)
        out['%d_%.4f'%(d,rho)]=dict(d=d,rho=rho,sigma=sig,xi=xi,rate=rate,exact=ex,phi1=phi1)
json.dump(out,open('logs/r1926c_entropy.json','w'),indent=1)
print('done')
