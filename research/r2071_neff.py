# -*- coding: utf-8 -*-
"""R1697h: N_eff asymptotics from the exact binomial carrier law + share table."""
import sys, math
from math import log, lgamma, sqrt, exp, pi
sys.stdout.reconfigure(encoding='utf-8')
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def lnfact(x): return lgamma(x+1)
def ln_dbld_odd(x): return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
def lnEY(d,n,l):
    k=int(round(n*d/(2*d-2))); s=k-l; m=l*(d-2); w=d*(d-1)
    A=lnfact(n)+lnfact((d-2)*k)-log(2.0)-lnfact(n-k)-ln_dbld_odd(d*n)
    return A-log(l)+log(m)-log(s)+(k-l)*log(d)+l*log(w)+lnC(d*n/2.0-l-1, k-l-1)
def neff(d,n,lmax=None):
    k=int(round(n*d/(2*d-2))); lmax=lmax or int(3.2*sqrt(n))+20
    ls=list(range(3,min(lmax,k//3)))
    v=[lnEY(d,n,l) for l in ls]; mx=max(v)
    w=[exp(x-mx) for x in v]; S=sum(w); S2=sum(x*x for x in w)
    return S*S/S2, ls[-1]
print('=== N_eff/sqrt(n) from exact law, and fit N_eff/sqrt(n) = K*(1 - c/sqrt(n)) ===')
pred={}
for d in (3,4,5,6):
    ns=(400,800,1600,3200,6400,12800) if d in (3,4) else (400,800,1600,3200,6400)
    rows=[]
    for n in ns:
        N,lmax=neff(d,n); rows.append((n,N/sqrt(n)))
    K=sqrt(pi*d/(2.0*(d-2))); pred[d]=(K,rows)
    print('  d=%d pred K=sqrt(pi d/(2(d-2)))=%.4f'%(d,K))
    print('      '+'  '.join('n=%d:%.4f'%t for t in rows))
print()
print('=== share table (exact law), d=4 n=1440 and d=3 n=800 ===')
for d,n in ((4,1440),(3,800)):
    k=int(round(n*d/(2*d-2))); ls=list(range(3,int(3.2*sqrt(n))+20)); ls=[l for l in ls if l<k//3]
    v=[lnEY(d,n,l) for l in ls]; mx=max(v); w=[exp(x-mx) for x in v]; S=sum(w)
    sh=[x/S for x in w]
    print('  d=%d n=%d k=%d  #classes=%d'%(d,n,k,len(ls)))
    for l in (3,5,10,20,30,40,int(sqrt(n)),int(1.5*sqrt(n)),int(2*sqrt(n)),int(2.5*sqrt(n)),int(3*sqrt(n))):
        if 3<=l<k//3:
            i=ls.index(l); print('    l=%4d share=%.5f  ln(share/share3)=%+.4f'%(l,sh[i],log(sh[i]/sh[0])))
    # half mass
    cum=0.0; half=None
    for i,x in enumerate(sh):
        cum+=x
        if cum>=0.5: half=ls[i]; break
    print('    half-mass l=%d  l/sqrt(n)=%.3f'%(half,half/sqrt(n)))
print()
print('=== check: linear cancellation at Stirling level: f~(l)=-ln l + ln m - ln(m/s)... residual linear slope ===')
for d,n in ((4,1600),(3,1600),(5,1600),(6,1600)):
    k=int(round(n*d/(2*d-2)))
    # slope of [f(l) - (-a l^2/n)] at small l should be O(1/n)
    h=1.0
    def ft( l):
        s=k-l; m=l*(d-2); w=d*(d-1)
        return (k-l)*log(d)+l*log(w)+lgamma(n*d/2.0-l)-lgamma(k-l)-log(s)+log(m)
    sl=(ft(6.0)-ft(4.0))/2.0
    print('  d=%d: linear slope of tilde-f at l~5: %+.3e (1/k=%.3e)'%(d,sl,1.0/k))
