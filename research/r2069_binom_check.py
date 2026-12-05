# -*- coding: utf-8 -*-
"""R1697f: verify the single-binomial closed form of E Y_l, extract a_d and N_eff constant."""
import sys, math
from math import log, lgamma, sqrt, exp
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def lnfact(x): return lgamma(x+1)
def ln_dbld_odd(x): return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
def lnEY_binom(d,n,l):
    """closed form: ln E Y_l = ln[n! ((d-2)k)! / (2 (n-k)! (dn-1)!!)] - ln l + ln(m/s) + (k-l) ln d + l ln w + ln C(dn/2-l-1, k-l-1)"""
    k=int(round(n*d/(2*d-2))); s=k-l; m=l*(d-2); w=d*(d-1)
    A=lnfact(n)+lnfact((d-2)*k)-log(2.0)-lnfact(n-k)-ln_dbld_odd(d*n)
    return A-log(l)+log(m)-log(s)+(k-l)*log(d)+l*log(w)+lnC(d*n/2.0-l-1, k-l-1)
print('=== (1) exactness of single-binomial closed form vs R1686 Lagrange closed form ===')
worst=0.0
for d in (3,4,5,6):
    for n in ((480,960,1440,2880) if d==4 else (200,400,800)):
        k=int(round(n*d/(2*d-2)))
        ls=[3,5,10,20,int(sqrt(n)),int(1.5*sqrt(n)),int(2.5*sqrt(n))]
        ls=[l for l in ls if 2*l<k]
        diffs=[abs(lnEY_binom(d,n,l)-ln_E(k,d,n,l)) for l in ls]
        worst=max(worst,max(diffs))
        print('  d=%d n=%4d k=%4d maxdiff=%.2e'%(d,n,k,max(diffs)))
print('  worst over grid: %.2e'%worst)
print()
print('=== (2) local quadratic coefficient of the exact profile, window l<=2.2 sqrt(n) ===')
def q2(d,n,L2=None):
    k=int(round(n*d/(2*d-2))); L2=L2 or int(2.2*sqrt(n)); base=lnEY_binom(d,n,3)
    ls=list(range(3,L2+1,2)); A=[[l-3.0,(l*l-9.0)] for l in ls]
    b=[lnEY_binom(d,n,l)-base for l in ls]
    m=len(A); M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(2)] for i in range(2)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(2)]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    c=(v[0]*M[1][1]-M[0][1]*v[1])/det; cc=(M[0][0]*v[1]-v[0]*M[1][0])/det
    return c* n, cc*n
for d in (3,4,5,6):
    ns=(400,800,1600,3200) if d<=4 else (400,800,1600)
    out=[]
    for n in ns:
        a,b=q2(d,n); out.append((n,a))
    print('  d=%d  a_d(fit)=%s   asym (d-2)/d=%.4f'%(d,' '.join('%d:%.4f'%t for t in out),(d-2.0)/d))
print()
print('=== (3) N_eff from exact formula vs sqrt(pi d /(2(d-2))) ===')
for d in (3,4,5,6):
    ns=(400,800,1600,3200) if d<=4 else (400,800,1600)
    row=[]
    for n in ns:
        k=int(round(n*d/(2*d-2)))
        ls=list(range(3,int(0.6*k)))
        val=[lnEY_binom(d,n,l) for l in ls]; mx=max(val)
        w=[exp(v-mx) for v in val]; S=sum(w); S2=sum(x*x for x in w)
        Neff=S*S/S2
        row.append((n,Neff/sqrt(n)))
    print('  d=%d N_eff/sqrt(n): %s   predicted sqrt(pi d/(2(d-2)))=%.4f'%(d,' '.join('%d:%.4f'%t for t in row),sqrt(math.pi*d/(2.0*(d-2)))))
