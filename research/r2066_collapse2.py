# -*- coding: utf-8 -*-
"""R1697c: how far does the u-collapse hold? and where does the curvature come from?"""
import sys, math
from math import log, lgamma, sqrt
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def lnfact(x): return lgamma(x+1)
def ln_dbld_odd(x): return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
def red_at_u(d,n,u):
    k=int(round(n*d/(2*d-2))); a0=(d-1.0)/(d-2); zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
    lo,hi=0.5,k-1.5
    for _ in range(300):
        mid=(lo+hi)/2
        if mid*(d-2)/sqrt(k-mid)<u: lo=mid
        else: hi=mid
    l=max(3,int(round((lo+hi)/2)))
    s=k-l; m=l*(d-2); w=d*(d-1)
    L=lnfact((d-2)*k)-ln_dbld_odd(d*n)
    lnSig=ln_E(k,d,n,l)-(lnC(n,l)+lnfact(l-1)-log(2.0)+L+lnC(n-l,s)+lnfact(s)+l*log(w))
    lin=m*log(a0)-s*log(zinf)
    return lnSig-lin-(log(m)-1.5*log(s)), l, s
print('extend collapse to large u (d=4):')
for n in (480,1440,2880):
    row=[]
    for u in (1,2,3,4,5,6,8,10,14,20):
        v,l,s=red_at_u(4,n,u); row.append((u,v,l))
    print('  n=%4d: '%n+' '.join('u=%.0f %+.4f(l=%d)'%(u,v,l) for u,v,l in row))
print()
print('d=3, n=800/1600:')
for n in (800,1600):
    row=[]
    for u in (1,2,3,4,5,6,8,10):
        v,l,s=red_at_u(3,n,u); row.append((u,v,l))
    print('  n=%4d: '%n+' '.join('u=%.0f %+.4f(l=%d)'%(u,v,l) for u,v,l in row))
print()
print('curvature of the exact profile, window l<=2 sqrt(n): fit lnEY_l = c0 + c1*l + c2*l^2')
for d,n in ((4,480),(4,960),(4,1440),(4,2880),(3,800),(5,800),(6,800)):
    k=int(round(n*d/(2*d-2))); base=ln_E(k,d,n,3); L2=2.0*sqrt(n)
    ls=[l for l in range(3,int(L2)+1,3)]
    # fit y = c1*(l-3) + c2*(l^2-9) with two params
    A=[[l-3.0,l*l-9.0] for l in ls]; b=[ln_E(k,d,n,l)-base for l in ls]
    m=len(A); M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(2)] for i in range(2)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(2)]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    c1=(v[0]*M[1][1]-M[0][1]*v[1])/det; c2=(M[0][0]*v[1]-v[0]*M[1][0])/det
    res=[b[k]-(c1*A[k][0]+c2*A[k][1]) for k in range(m)]
    rms=sqrt(sum(r*r for r in res)/m)
    print('  d=%d n=%4d: c1=%+.5f  c2*n=%+.4f (= -a?) rms=%.5f  window l=3..%d'%(d,n,c1,c2*n,rms,ls[-1]))
