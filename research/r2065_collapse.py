# -*- coding: utf-8 -*-
"""R1697b: collapse of the Sigma term on u = m/sqrt(s); crossover function."""
import sys, math
from math import log, exp, lgamma, sqrt
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def lnfact(x): return lgamma(x+1)
def ln_dbld_odd(x): return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
def sig_terms(d,n,l):
    k=int(round(n*d/(2*d-2))); s=k-l; m=l*(d-2); w=d*(d-1)
    zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1)); a0=(d-1.0)/(d-2)
    L=lnfact((d-2)*k)-ln_dbld_odd(d*n)
    t1=lnC(n,l); t2=lnfact(l-1)-log(2.0); t3=lnC(n-l,s); t4=lnfact(s); t5=l*log(w)
    lnSig=ln_E(k,d,n,l)-(t1+t2+L+t3+t4+t5)
    lin=m*log(a0)-s*log(zinf)
    Psi=lnSig-lin
    u=m/sqrt(s)
    return dict(s=s,m=m,u=u,lnSig=lnSig,lin=lin,Psi=Psi,red=Psi-(log(m)-1.5*log(s)))
print('collapse test: red = lnSig - [m ln a0 - s ln zinf] - [ln m - 1.5 ln s]')
print('d=4: n=480/960/1440/2880, u=0.2,0.4,0.6,0.8,1.0,1.5,2.0,2.5,3.0')
for n in (480,960,1440,2880):
    k=int(round(n*4/6.0)); row=[]
    for x in (0.2,0.4,0.6,0.8,1.0,1.5,2.0,2.5,3.0):
        u=x; # solve l from u = l*2/sqrt(k-l)
        lo,hi=0.1,k*0.999
        for _ in range(200):
            mid=(lo+hi)/2
            if mid*2/sqrt(k-mid)<u: lo=mid
            else: hi=mid
        l=int(round((lo+hi)/2))
        q=sig_terms(4,n,l); row.append((x,q['red']))
    print('  n=%4d: '%n+' '.join('x=%.1f %.4f'%(x,v) for x,v in row))
print()
print('d=3: n=800/1600, u grid')
for n in (800,1600):
    row=[]
    for x in (0.2,0.4,0.6,0.8,1.0,1.5,2.0,2.5,3.0):
        k=int(round(n*3/4.0)); lo,hi=0.1,k*0.999
        for _ in range(200):
            mid=(lo+hi)/2
            if mid*1/sqrt(k-mid)<x: lo=mid
            else: hi=mid
        l=int(round((lo+hi)/2)); q=sig_terms(3,n,l); row.append((x,q['red']))
    print('  n=%4d: '%n+' '.join('x=%.1f %.4f'%(x,v) for x,v in row))
print()
print('d=5/6 at n=800')
for d in (5,6):
    n=800; row=[]
    for x in (0.2,0.4,0.6,0.8,1.0,1.5,2.0,2.5,3.0):
        k=int(round(n*d/(2*d-2.0))); lo,hi=0.1,k*0.999
        for _ in range(200):
            mid=(lo+hi)/2
            if mid*(d-2)/sqrt(k-mid)<x: lo=mid
            else: hi=mid
        l=int(round((lo+hi)/2)); q=sig_terms(d,n,l); row.append((x,q['red']))
    print('  d=%d n=%4d: '%(d,n)+' '.join('x=%.1f %.4f'%(x,v) for x,v in row))
