# -*- coding: utf-8 -*-
import sys, math, json
from math import log, exp, sqrt, isfinite
import numpy as np
from scipy.optimize import minimize_scalar, brentq
sys.stdout.reconfigure(encoding='utf-8')
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
def alpha(d): return d/(2.0*d-2.0)
def rinf(d):
    a=alpha(d); b=1-a
    return -(d*b*log(2) + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def vars_of(d,tau,w):
    a=alpha(d); b=1-a
    sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    return b,sig,rho,r,lam
def psi(d,tau,w):
    b,sig,rho,r,lam=vars_of(d,tau,w)
    if not (sig>1e-13 and rho>1e-13 and r>1e-13 and lam>1e-13 and w>1e-13 and w<sig): return -1e9
    ent=Hf(b)+b*Hf(tau/b)+(1-b)*Hf((b-tau)/(1-b))
    return (ent + 2*sig*Hf(w/sig) + (w*log(w)-w) + rho*Hf(r/rho) + r*log(r)-r
            + 0.5*lam*(log(lam)-1) - 0.5*d*(log(d)-1))
def wrange(d,tau):
    b,sig,rho,r,lam=vars_of(d,tau,0.0)
    wlo=max(1e-10, sig-(rho-d*tau)/2.0)
    whi=min(sig*(1-1e-10), (2*sig+d*tau)/2.0*(1-1e-12))
    if whi<=wlo: return None
    return wlo,whi
def fmax_over_w(d,tau):
    wr=wrange(d,tau)
    if wr is None: return -1e9,None
    wlo,whi=wr
    def neg(w): return -psi(d,tau,w)
    res=minimize_scalar(neg,bounds=(wlo,whi),method='bounded',options={'xatol':1e-12})
    return -res.fun,res.x
def global_max(d,ngrid=2000):
    a=alpha(d); b=1-a
    best=(-1e9,None,None)
    taus=[b*i/ngrid for i in range(1,ngrid)]
    vals=[]
    for tau in taus:
        v,w=fmax_over_w(d,tau)
        vals.append((tau,v,w))
        if v>best[0]: best=(v,tau,w)
    # local refine in tau
    i=max(range(len(vals)),key=lambda k:vals[k][1])
    lo=taus[max(0,i-2)]; hi=taus[min(len(taus)-1,i+2)]
    def neg(tau): return -fmax_over_w(d,tau)[0]
    res=minimize_scalar(neg,bounds=(lo,hi),method='bounded',options={'xatol':1e-13})
    tau=res.x; v,w=fmax_over_w(d,tau)
    if v>best[0]: best=(v,tau,w)
    return best
def diag_w(d):
    a=alpha(d); b=1-a; tau=b*b
    b2,sig,rho,_,_=vars_of(d,tau,0.0)
    # w^2 + w*(rho-d*tau) - sig^2 = 0
    A=rho-d*tau
    return (-A+sqrt(A*A+4*sig*sig))/2.0
def diag_val(d):
    a=alpha(d); b=1-a; tau=b*b; w=diag_w(d)
    return psi(d,tau,w)
print('--- (1) identity check: Psi(diag) - 2(H-rinf) ---')
for d in [3,3.5,4,4.3,4.5,4.8,5,6]:
    dv=diag_val(d); two=2*(Hf(1-alpha(d))-rinf(d))
    print('d=%.2f  Psi_diag=%.12f  2(H-rinf)=%.12f  diff=%+.2e  w*=%.9f  tau*=b^2=%.9f'%(d,dv,two,dv-two,diag_w(d),(1-alpha(d))**2))
print()
print('--- (2) local stability of the diagonal (Hessian eigenvalues) ---')
for d in [3,4,4.2,4.4,4.6,4.8,5.0]:
    a=alpha(d); b=1-a; tau0=b*b; w0=diag_w(d)
    h=1e-6
    f=psi
    fpp=f(d,tau0+h,w0)-2*f(d,tau0,w0)+f(d,tau0-h,w0)
    fqq=f(d,tau0,w0+h)-2*f(d,tau0,w0)+f(d,tau0,w0-h)
    fpq=(f(d,tau0+h,w0+h)-f(d,tau0+h,w0-h)-f(d,tau0-h,w0+h)+f(d,tau0-h,w0-h))/4
    M=np.array([[fpp,fpq],[fpq,fqq]])/h**2
    ev=np.linalg.eigvalsh(M)
    print('d=%.2f  H diag=(%+.4f,%+.4f) off=%+.4f  eig=(%+.4f,%+.4f)'%(d,M[0,0],M[1,1],M[0,1],ev[0],ev[1]))
print()
print('--- (3) global maximum vs diagonal; find crossing d_c ---')
def excess(d):
    v,tau,w=global_max(d,ngrid=800)
    two=2*(Hf(1-alpha(d))-rinf(d))
    return v-two,tau,w
tab=[]
for d in [4.0,4.1,4.2,4.3,4.4,4.45,4.5,4.6,4.7,4.8,5.0,5.5,6.0,7.0,8.0,9.0,10.0,12.0]:
    e,tau,w=excess(d)
    a=alpha(d); b=1-a
    tab.append(dict(d=d,excess=e,tau=tau,w=w,b2=b*b))
    print('d=%.2f  excess=%+.6f  tau*=%.5f (b^2=%.5f)  w*=%.5f'%(d,e,tau,b*b,w))
json.dump(tab,open('logs/r1804_psi_excess.json','w'),indent=1)
