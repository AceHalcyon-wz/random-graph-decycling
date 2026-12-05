# -*- coding: utf-8 -*-
# r1926b: entropy functional (exact-gammaln at large N), saddle in (sigma,xi), curvature, rho_div roots
import math, json, numpy as np
from scipy.special import gammaln as LG
from scipy.optimize import minimize_scalar, brentq
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
def fphi(d,rho,sig,xi,N=200000.0):
    nu1=rho*(1-sig); nu2=sig*rho; nu3=nu1; nu4=1-rho*(2-sig)
    if nu1<-1e-14 or nu2<-1e-14 or nu4<-1e-14: return None
    N1,N2,N3,N4=d*nu1*N,d*nu2*N,d*nu3*N,d*nu4*N
    e13=xi*N; e14=N1-e13; e34=N3-e13; e24=N2; e44=(N4-e14-e24-e34)/2.0
    if min(e13,e14,e34,e44)<-1e-9*N: return None
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(e13+1.0)-LG(e14+1.0)-LG(e24+1.0)-LG(e34+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    M=d*N
    tot=LG(M+1.0)-(M/2.0)*math.log(2.0)-LG(M/2.0+1.0)
    return (lc-tot)/N
def sig_bounds(d,rho):
    return max(1e-9,(2*rho-1)/rho+1e-9), 1.0
def xi_bounds(d,rho,sig):
    return max(0.0,d*(4*rho-2*sig*rho-1)/2.0), d*rho*(1-sig)
def saddle_xi(d,rho,sig):
    lo,hi=xi_bounds(d,rho,sig)
    if hi<lo-1e-12: return None
    if hi-lo<=1e-12:
        v=fphi(d,rho,sig,0.5*(lo+hi))
        return (0.5*(lo+hi),v) if v is not None else None
    f=lambda x:(lambda v: 1e9 if v is None else -v)(fphi(d,rho,sig,x))
    r=minimize_scalar(f,bounds=(lo,hi),method='bounded',options=dict(xatol=1e-12))
    v=fphi(d,rho,sig,r.x)
    return (r.x,-v) if v is not None else None
def G_of_sig(d,rho,sig):
    b=saddle_xi(d,rho,sig)
    if b is None: return -1e18
    return b[1]+rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho)), b[0]
def F_of_sig(d,rho,sig,phi1):
    G,xi=G_of_sig(d,rho,sig)
    return G-Hb(rho)-2*phi1
def saddle(d,rho,lo_hint=None):
    a,b=sig_bounds(d,rho)
    grid=np.linspace(a,b,400)
    vals=[G_of_sig(d,rho,s)[0] for s in grid]
    i=int(np.argmax(vals)); lo=grid[max(0,i-3)]; hi=grid[min(len(grid)-1,i+3)]
    r=minimize_scalar(lambda s:-G_of_sig(d,rho,s)[0],bounds=(lo,hi),method='bounded',options=dict(xatol=1e-13))
    G,xi=G_of_sig(d,rho,r.x)
    return r.x,G,xi
def exact_rate(d,rho,n):
    from scipy.special import gammaln as LG2
    m=int(round(rho*n))
    tot=LG2(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG2(d*n/2.0+1.0)
    lnC=lambda a,b: LG2(a+1.0)-LG2(b+1.0)-LG2(a-b+1.0)
    logs=[]
    for s in range(max(0,2*m-n),m+1):
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        if N4<0: continue
        need=N1+N2+N3-N4; xlo=max(0,-(-need//2)); xhi=min(N1,N3)
        if xhi<xlo: continue
        x=np.arange(xlo,xhi+1,dtype=np.float64); e44=(N4-N1-N2-N3+2*x)/2.0
        lc=(LG2(N1+1.0)+LG2(N2+1.0)+LG2(N3+1.0)+LG2(N4+1.0)-LG2(x+1.0)-LG2(N1-x+1.0)-LG2(N2+1.0)-LG2(N3-x+1.0)-(e44*math.log(2.0)+LG2(e44+1.0)))
        mx=lc.max(); lcx=mx+math.log(np.exp(lc-mx).sum())
        logs.append(lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)+lcx-tot)
    logs=np.array(logs); mx=logs.max(); lnEX2=mx+math.log(np.exp(logs-mx).sum())
    s=m; N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc=LG2(N2+1.0)+LG2(N4+1.0)-LG2(N2+1.0)-(e44*math.log(2.0)+LG2(e44+1.0))
    lnEX=lnC(n,m)+lc-tot
    return lnEX2-2.0*lnEX
out={}
print('--- saddle vs exact ---')
for d,rho in [(4,1/3.0),(4,0.31),(4,0.35),(4,0.30),(3,0.40),(3,0.25),(3,0.35),(5,0.30),(5,0.375),(6,0.30)]:
    phi1=fphi(d,rho,1.0,0.0)
    sig,G,xi=saddle(d,rho)
    rate=G-Hb(rho)-2*phi1
    ex=[exact_rate(d,rho,n) for n in (2000,4000,8000)]
    dev=[(ex[i]-rate*(n))/(n) for i,n in enumerate((2000,4000,8000))]
    print('d=%d rho=%.4f sig*=%.5f xi*=%.5f phi1=%.6f rate=%.7f exact ln ratio=%s  dev/n=%s'%(
        d,rho,sig,xi,phi1,rate,['%.5f'%e for e in ex],['%.2e'%v for v in dev]),flush=True)
    out['%d_%.4f'%(d,rho)]=dict(d=d,rho=rho,sigma=sig,xi=xi,phi_single=phi1,rate=rate,exact=ex)
json.dump(out,open('logs/r1926b_entropy.json','w'),indent=1)
print('done')
