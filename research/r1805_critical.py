# -*- coding: utf-8 -*-
import sys, math, json
from math import log, exp, sqrt
import numpy as np
from scipy.optimize import minimize_scalar, brentq
sys.stdout.reconfigure(encoding='utf-8')
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
def alpha(d): return d/(2.0*d-2.0)
def rinf(d):
    a=alpha(d); b=1-a
    return -(d*b*log(2) + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def psi(d,tau,w):
    a=alpha(d); b=1-a
    sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    if not (sig>1e-14 and rho>1e-14 and r>1e-14 and lam>1e-14 and w>1e-14 and w<sig): return -1e9
    ent=Hf(b)+b*Hf(tau/b)+(1-b)*Hf((b-tau)/(1-b))
    return (ent + 2*sig*Hf(w/sig) + (w*log(w)-w) + rho*Hf(r/rho) + r*log(r)-r
            + 0.5*lam*(log(lam)-1) - 0.5*d*(log(d)-1))
def diag_w(d):
    a=alpha(d); b=1-a; tau=b*b
    sig=d*(b-tau); rho=d*(1-2*b+tau); A=rho-d*tau
    return (-A+sqrt(A*A+4*sig*sig))/2.0
def hess_diag(d,h=1e-6):
    a=alpha(d); b=1-a; t0=b*b; w0=diag_w(d)
    f=lambda t,w: psi(d,t,w)
    ftt=(f(t0+h,w0)-2*f(t0,w0)+f(t0-h,w0))/h**2
    fww=(f(t0,w0+h)-2*f(t0,w0)+f(t0,w0-h))/h**2
    ftw=(f(t0+h,w0+h)-f(t0+h,w0-h)-f(t0-h,w0+h)+f(t0-h,w0-h))/(4*h*h)
    return np.array([[ftt,ftw],[ftw,fww]])
def lam_max(d):
    M=hess_diag(d); return np.linalg.eigvalsh(M)[-1]
print('--- critical d_c: LARGEST Hessian eigenvalue at the diagonal crosses zero ---')
for d in [4.20,4.22,4.24,4.26,4.28,4.30,4.32,4.34,4.36]:
    print('d=%.3f  eig_max=%+.6e  eig=(%s)'%(d,lam_max(d),np.array2string(np.linalg.eigvalsh(hess_diag(d)),precision=4)))
dc=brentq(lam_max,4.2,4.45,xtol=1e-13,rtol=1e-15)
print('d_c = %.13f'%dc)
Hc=hess_diag(dc)
print('Hessian at d_c:\n',Hc)
print('eigs',np.linalg.eigvalsh(Hc),' det=%.6e'%np.linalg.det(Hc))
print('diag data at d_c: alpha=%.12f b=%.12f tau*=%.12f w*=%.12f'%(alpha(dc),1-alpha(dc),(1-alpha(dc))**2,diag_w(dc)))
print()
print('--- gamma_d (refined global max) ---')
def gw(d,tau):
    b=1-alpha(d); sig=d*(b-tau); rho=d*(1-2*b+tau)
    wlo=max(1e-13,sig-(rho-d*tau)/2.0); whi=min(sig*(1-1e-13),(2*sig+d*tau)/2.0*(1-1e-13))
    if whi<=wlo: return -1e9,0.0
    r=minimize_scalar(lambda w:-psi(d,tau,w),bounds=(wlo,whi),method='bounded',options={'xatol':1e-15})
    return -r.fun,r.x
def gmax(d,ngrid=3000):
    b=1-alpha(d); best=(-1e9,None,None); taus=[b*i/ngrid for i in range(1,ngrid)]
    vals=[]
    for tau in taus:
        v,w=gw(d,tau); vals.append(v)
        if v>best[0]: best=(v,tau,w)
    i=int(np.argmax(vals)); lo=taus[max(0,i-2)]; hi=taus[min(len(taus)-1,i+2)]
    r=minimize_scalar(lambda t:-gw(d,t)[0],bounds=(lo,hi),method='bounded',options={'xatol':1e-15})
    tau=r.x; v,w=gw(d,tau)
    if v>best[0]: best=(v,tau,w)
    return best
gam={}
for d in [5.0,5.5,6.0,7.0,8.0,10.0,12.0]:
    v,tau,w=gmax(d)
    e=v-2*(Hf(1-alpha(d))-rinf(d)); gam[d]=e
    print('d=%.2f  gamma=%+.9f  tau*=%.6f (b^2=%.6f)  w*=%.6f'%(d,e,tau,(1-alpha(d))**2,w))
print()
print('--- near-critical exponent ---')
pts=[]
for dd in [0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.2]:
    d=dc+dd; v,tau,w=gmax(d,2000); e=v-2*(Hf(1-alpha(d))-rinf(d))
    pts.append((dd,e))
    print('d=dc+%.4f  gamma=%+.4e  tau*=%.5f  (b^2=%.5f)'%(dd,e,tau,(1-alpha(d))**2))
lns=[(math.log(a),math.log(b)) for a,b in pts if b>0]
if len(lns)>=3:
    A=np.array([[1,x] for x,y in lns]); yy=np.array([y for x,y in lns])
    sol,res,_,_=np.linalg.lstsq(A,yy,rcond=None)
    print('fit log gamma = %.4f + %.4f log(d-dc)  (exponent p=%.4f)'%(sol[0],sol[1],sol[1]))
json.dump(dict(dc=dc,gamma={str(k):v for k,v in gam.items()},near=[(a,b) for a,b in pts]),open('logs/r1805_critical.json','w'),indent=1)
