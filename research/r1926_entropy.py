# -*- coding: utf-8 -*-
# r1926: analytic entropy functional for the 4-block overlap Laplace, vs exact machine
import math, json, numpy as np
from scipy.optimize import minimize_scalar
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
def phi(d,rho,sig,xi,n=1.0):
    nu1=nu3=rho*(1-sig); nu2=sig*rho; nu4=1-rho*(2-sig)
    if min(nu1,nu2,nu4)<0: return None
    N=[d*nu1*n,d*nu2*n,d*nu3*n,d*nu4*n]
    e13=xi*n; e14=d*nu1*n-e13; e34=d*nu3*n-e13; e24=d*nu2*n
    e44=(N[3]-e14-e24-e34)/2.0
    if e13<-1e-12 or e14<-1e-12 or e34<-1e-12 or e44<-1e-12: return None
    def lf(x): return x*math.log(x)-x+0.5*math.log(2*math.pi*x) if x>0 else 0.0
    S=sum(lf(N[i]) for i in range(4))-lf(e13)-lf(e14)-lf(e24)-lf(e34)-(e44*math.log(2.0)+lf(e44))
    M=d*n
    ltot=M*math.log(M)-M+0.5*math.log(2*math.pi*M)-(M/2.0)*math.log(2.0)-lf(M/2.0)
    return (S-ltot)/n
def Gmax(d,rho,ret=False):
    # phi at sigma=1 (single condition): check limit
    def best(sig):
        xhi=d*rho*(1-sig)
        xlo=max(0.0,d*(4*rho-2*sig*rho-1)/2.0)
        if xhi<xlo-1e-12: return None
        if xhi-xlo<=1e-12:
            xm=0.5*(xlo+xhi); v=phi(d,rho,sig,xm,1.0)
            return (xm,v) if v is not None else None
        def f(xi):
            v=phi(d,rho,sig,xi,1.0)
            return 1e9 if v is None else -v
        r=minimize_scalar(f,bounds=(xlo,xhi),method='bounded',options=dict(xatol=1e-13))
        v=phi(d,rho,sig,r.x,1.0)
        return (r.x,-v) if v is not None else None
    def Fsig(sig):
        b=best(sig)
        if b is None: return -1e18,None
        return b[1]+rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho)),b
    # coarse then golden over sigma
    sgrid=np.linspace(max(1e-6,(2*rho-1)/rho+1e-6),1.0,200)
    vals=[Fsig(s) for s in sgrid]
    i=int(np.argmax([v[0] for v in vals]))
    lo=sgrid[max(0,i-3)]; hi=sgrid[min(len(sgrid)-1,i+3)]
    r=minimize_scalar(lambda s:-Fsig(s)[0],bounds=(lo,hi),method='bounded',options=dict(xatol=1e-12))
    val=Fsig(r.x)
    return (r.x,val[0],val[1]) if ret else (r.x,val[0])
def lratio_rate(d,rho,n):
    from scipy.special import gammaln as LG
    m=int(round(rho*n))
    tot=LG(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG(d*n/2.0+1.0)
    lnC=lambda a,b: LG(a+1.0)-LG(b+1.0)-LG(a-b+1.0)
    logs=[]
    for s in range(max(0,2*m-n),m+1):
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        if N4<0: continue
        need=N1+N2+N3-N4; xlo=max(0,-(-need//2)); xhi=min(N1,N3)
        if xhi<xlo: continue
        x=np.arange(xlo,xhi+1,dtype=np.float64); e44=(N4-N1-N2-N3+2*x)/2.0
        lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)-LG(x+1.0)-LG(N1-x+1.0)-LG(N2+1.0)-LG(N3-x+1.0)-(e44*math.log(2.0)+LG(e44+1.0)))
        mx=lc.max(); lcx=mx+math.log(np.exp(lc-mx).sum())
        logs.append(lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)+lcx-tot)
    logs=np.array(logs); mx=logs.max(); lnEX2=mx+math.log(np.exp(logs-mx).sum())
    s=m; N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc=LG(N2+1.0)+LG(N4+1.0)-LG(N2+1.0)-(e44*math.log(2.0)+LG(e44+1.0))
    lnEX=lnC(n,m)+lc-tot
    return lnEX2-2.0*lnEX
out={}
for d,rhos in [(4,[1/3.0,0.31,0.35,0.30]),(3,[0.40,0.25,0.35]),(5,[0.30,0.375])]:
    for rho in rhos:
        sig,val,b=Gmax(d,rho,ret=True)
        ph1=phi(d,rho,1.0,0.0,1.0)   # sigma=1: xi=0
        Hp=Hb(rho)
        lr_rate=val-Hp-2*ph1
        row=dict(d=d,rho=rho,sigma=round(sig,6),xi=round(b[0],6),G=val,phi_single=ph1,rate=lr_rate)
        for n in (2000,4000,8000,16000):
            row['n%d'%n]=lratio_rate(d,rho,n)/n
        out.setdefault('%d_%.4f'%(d,rho),row)
        print('d=%d rho=%.4f sigma*=%.4f xi*=%.4f G=%.6f phi1=%.6f  rate=%.6f | exact/n: %s'%(
            d,rho,sig,b[0],val,ph1,lr_rate,' '.join('%.6f'%row['n%d'%n] for n in (2000,4000,8000,16000))),flush=True)
json.dump(out,open('logs/r1926_entropy.json','w'),indent=1)
print('done')
