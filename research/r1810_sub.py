# -*- coding: utf-8 -*-
import sys
from math import lgamma, log, exp, pi
sys.stdout.reconfigure(encoding='utf-8')
LN2=log(2.0)
def log_dfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LN2-lgamma(mm//2+1)
def alpha(d): return d/(2.0*d-2.0)
def rinf(d):
    a=alpha(d); b=1-a
    return -(d*b*LN2 + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
for d in [3,4]:
    a=alpha(d); b=1-a; print('=== d=%d (alpha=%.6f b=%.6f rinf=%.9f H(b)=%.9f) ==='%(d,a,b,rinf(d),Hf(b)))
    for n in [300,1200,4800]:
        if abs(a*n-round(a*n))>1e-9: continue
        k=int(round(a*n)); m=n-k
        logC = lgamma(n+1)-lgamma(m+1)-lgamma(k+1)
        logp = lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m)-log_dfact(d*n)
        predC = n*Hf(b) - 0.5*log(2*pi*n*b*(1-b))
        print(' n=%5d  logC/n-H=%.6e  (logC-predC)=%+.6f | logp/n+rinf=%.6e  (logp+rinf*n)=%+.6f | logp-flog=%.6f'%(
            n, logC/n-Hf(b), logC-predC, logp/n+rinf(d), logp+rinf(d)*n, logp-( -rinf(d)*n+0.5*log(n))))
    # subleading constants
    print()
for d in [3,4]:
    a=alpha(d); b=1-a
    print('=== d=%d: cE and c2 residuals ==='%d)
    for n in [300,600,1200,2400,4800]:
        if abs(a*n-round(a*n))>1e-9: continue
        k=int(round(a*n)); m=n-k
        logEX=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m))-log_dfact(d*n)
        cE = logEX - n*(Hf(b)-rinf(d)) + 0.5*log(n)
        print('  n=%5d  cE=%.6f'%(n,cE))
