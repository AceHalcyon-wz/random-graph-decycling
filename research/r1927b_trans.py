# -*- coding: utf-8 -*-
# r1927b: rho_div roots via first-order transition (fixed), plus near-threshold branch table
import math, json, numpy as np
from scipy.special import gammaln as LG
from scipy.optimize import minimize_scalar, brentq
Hb=lambda x: 0.0 if x<=0 or x>=1 else -x*math.log(x)-(1-x)*math.log(1-x)
def fphi(d,rho,sig,xi,N=1000000.0):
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
def F(d,rho,sig):
    b=best_xi(d,rho,sig)
    if b is None: return None
    g=b[1]+rho*Hb(sig)+(1-rho)*Hb(rho*(1-sig)/(1-rho))
    return g-Hb(rho)-2.0*fphi(d,rho,1.0,0.0), b[0]
def branches(d,rho):
    """return list of (sigma,F,xi) local maxima with sigma>rho+0.02"""
    xs=np.linspace(max(1e-9,(2*rho-1)/rho+1e-9),1.0,90)
    ys=[]
    for s in xs:
        v=F(d,rho,s); ys.append(-1e18 if v is None else v[0])
    res=[]
    for i in range(1,len(xs)-1):
        if ys[i]>=ys[i-1] and ys[i]>=ys[i+1]:
            a,b=xs[i-1],xs[i+1]
            r=minimize_scalar(lambda s:-F(d,rho,s)[0],bounds=(a,b),method='bounded',options=dict(xatol=1e-13))
            v=F(d,rho,r.x)
            if v and r.x>rho+0.02: res.append((r.x,v[0],v[1]))
    return sorted(res,key=lambda t:t[0])
out={}
print('=== rho_div = root of high-overlap-branch rate ===')
for d,guess in [(3,0.4135),(4,0.366),(5,0.3166),(6,0.3094)]:
    def hb(rho):
        bs=branches(d,rho)
        if not bs: return 1.0
        return max(b[1] for b in bs)
    lo,hi=guess-0.03,guess+0.03
    vals=[(r,hb(r)) for r in np.linspace(lo,hi,7)]
    root=brentq(lambda r: hb(r), lo, hi, xtol=1e-7)
    bs=branches(d,root)
    bh=max(bs,key=lambda t:t[1])
    print('  d=%d rho_div=%.6f  high branch: sigma*=%.4f xi*=%.4f rate=%.2e  (branches=%d)'%(d,root,bh[0],bh[2],bh[1],len(bs)),flush=True)
    out['rhodiv_%d'%d]=dict(root=root,sigma=bh[0],xi=bh[2],rate=bh[1])
print('=== near-threshold table d=4 ===')
tab=[]
for rho in (0.34,0.35,0.355,0.36,0.362,0.364,0.365,0.3655,0.366,0.3663,0.3666,0.367,0.368,0.37,0.375):
    bs=branches(4,rho); bh=max(bs,key=lambda t:t[1]) if bs else None
    s0=F(4,rho,rho)
    row=dict(rho=rho,typ_sigma=rho,typ=F(4,rho,rho)[0] if s0 else None,
             high=dict(sigma=bh[0],rate=bh[1],xi=bh[2]) if bh else None)
    tab.append(row)
    print('  rho=%.4f  typ branch F=%.2e | high: sigma=%.4f rate=%.2e'%(rho,row['typ'],bh[0] if bh else -1,bh[1] if bh else -1),flush=True)
out['tab4']=tab
print('=== near-threshold table d=3,5,6 ===')
for d in (3,5,6):
    rd=out['rhodiv_%d'%d]['root']
    for rho in (rd-0.01,rd-0.003,rd,rd+0.003,rd+0.01):
        bs=branches(d,rho); bh=max(bs,key=lambda t:t[1]) if bs else None
        print('  d=%d rho=%.4f high: sigma=%.4f rate=%.2e'%(d,rho,bh[0] if bh else -1,bh[1] if bh else -1),flush=True)
json.dump(out,open('logs/r1927b_trans.json','w'),indent=1,default=str)
print('done')
