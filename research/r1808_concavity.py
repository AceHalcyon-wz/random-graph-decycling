# -*- coding: utf-8 -*-
import sys, math, json
from math import log, sqrt
from scipy.optimize import minimize_scalar
sys.stdout.reconfigure(encoding='utf-8')
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
def alpha(d): return d/(2.0*d-2.0)
def rinf(d):
    a=alpha(d); b=1-a
    return -(d*b*log(2) + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def psi(d,tau,w):
    a=alpha(d); b=1-a
    sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    if not (sig>1e-15 and rho>1e-15 and r>1e-15 and lam>1e-15 and w>1e-15 and w<sig): return -1e9
    ent=Hf(b)+b*Hf(tau/b)+(1-b)*Hf((b-tau)/(1-b))
    return (ent + 2*sig*Hf(w/sig) + (w*log(w)-w) + rho*Hf(r/rho) + r*log(r)-r
            + 0.5*lam*(log(lam)-1) - 0.5*d*(log(d)-1))
def phi(d,tau):
    a=alpha(d); b=1-a
    sig=d*(b-tau); rho=d*(1-2*b+tau)
    wlo=max(1e-14,sig-(rho-d*tau)/2.0); whi=min(sig*(1-1e-14),(2*sig+d*tau)/2.0*(1-1e-14))
    if whi<=wlo: return -1e9
    r=minimize_scalar(lambda w:-psi(d,tau,w),bounds=(wlo,whi),method='bounded',options={'xatol':1e-15})
    return -r.fun
print('--- tau-stationarity at the diagonal: dPsi/dtau (envelope) should vanish ---')
for d in [3,4,4.3828070398738,5,6]:
    a=alpha(d); b=1-a; t0=b*b; h=1e-6
    d1=(phi(d,t0+h)-phi(d,t0-h))/(2*h)
    d2=(phi(d,t0+h)-2*phi(d,t0)+phi(d,t0-h))/h**2
    print('d=%.6f  dphi/dtau=%.3e   d2phi/dtau2=%.6f'%(d,d1,d2))
print()
print('--- concavity of phi_d(tau) on (0,b) ---')
for d in [3,3.5,4,4.1,4.3,4.3828,4.5,5,6]:
    a=alpha(d); b=1-a; N=400
    taus=[b*(i+0.5)/N for i in range(N)]
    vals=[phi(d,t) for t in taus]
    steps=[vals[i+1]-vals[i] for i in range(N-1)]
    inc=sum(1 for s in steps if s>0); dec=sum(1 for s in steps if s<0)
    # count local maxima
    loc=sum(1 for i in range(1,N-1) if vals[i]>vals[i-1] and vals[i]>vals[i+1])
    imax=max(range(N),key=lambda i:vals[i])
    print('d=%.4f  #up=%d #down=%d  local maxima=%d  argmax tau=%.6f (b^2=%.6f)  |max-(2(H-rinf))|=%.2e'%(
        d,inc,dec,loc,taus[imax],b*b,abs(vals[imax]-2*(Hf(b)-rinf(d)))))
print()
print('--- finer scan for d=5 (bimodality) ---')
for d in [4.5,4.8,5,6]:
    a=alpha(d); b=1-a; N=600
    taus=[b*(i+0.5)/N for i in range(N)]
    vals=[phi(d,t) for t in taus]
    # local maxima with values
    locs=[(taus[i],vals[i]) for i in range(1,N-1) if vals[i]>vals[i-1] and vals[i]>vals[i+1]]
    print('d=%.2f  nloc=%d  maxima:'%(d,len(locs)),['(%.4f,%.6f)'%x for x in locs])
