# -*- coding: utf-8 -*-
"""R1697g: Stirling structure of the profile: exact derivatives at l=0, quartic bias, N_eff."""
import sys, math
from math import log, lgamma, sqrt, exp, pi
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, digamma, polygamma, loggamma, binomial
mp.dps=40
def f_profile(d,n,l):
    """exact log E Y_l minus constants that do not depend on l: 
       f = -ln l + ln(m/s) + (k-l) ln d + l ln w + lnGamma(dn/2-l) - lnGamma(k-l)"""
    k=n*d/(2.0*d-2.0); s=k-l; m=l*(d-2.0); w=d*(d-1.0)
    return -log(l)+log(m)-log(s)+(k-l)*log(d)+l*log(w)+loggamma(n*d/2.0-l)-loggamma(k-l)
print('=== derivatives at l=0 (all in units that make f = c0 + c1 l + c2 l^2 + c4 l^4) ===')
for d in (3,4,5,6):
    n=1600; k=n*d/(2.0*d-2.0)
    # c2 = (1/2) f''(0), f''(0) = psi1(dn/2) - psi1(k) + (1/s^2 - ... ) small; compute numerically via diff
    h=mpf('1e-6')
    vals=[f_profile(d,n,mpf(3)+j*h) for j in range(-3,4)]
    f2=(vals[4]-2*vals[3]+vals[2])/(h*h)   # at l=3
    c2_meas=f2/2
    # analytic at l=0
    f2_0=polygamma(1,n*d/2.0)-polygamma(1,k)
    f4_0=polygamma(3,n*d/2.0)-polygamma(3,k)
    print('  d=%d: f2(l=3)=%.6e per unit l^2 ; analytic f2(0)=%.6e (=-2(d-2)/(dn)=%.6e) ; a_n0=%.5f ; f4(0)=%.6e'%(
        d,float(f2),float(f2_0),-2.0*(d-2.0)/(d*n),float(-f2_0*n/2.0),float(f4_0)))
print()
print('=== four-term fit of the exact profile in window l<=2.5 sqrt n: y = c1 L + c2 L2 + c3 L3 + c4 L4 ===')
def fit(d,n,deg=4,mult=2.5):
    k=int(round(n*d/(2*d-2))); L2=int(mult*sqrt(n)); base=f_profile(mpmath_d(d,n),3) if False else None
    ls=list(range(3,L2+1,2))
    ys=[float(f_profile(d,n,l)) for l in ls]
    y0=ys[0]
    A=[[ (l-3.0)**j for j in range(1,deg+1)] for l in ls]
    b=[y-y0 for y in ys]
    m=len(A)
    M=[[float(sum(A[kk][i]*A[kk][j] for kk in range(m))) for j in range(deg)] for i in range(deg)]
    v=[float(sum(A[kk][i]*b[kk] for kk in range(m))) for i in range(deg)]
    Mm=[row[:]+[v[i]] for i,row in enumerate(M)]
    for c in range(deg):
        p=max(range(c,deg),key=lambda r:abs(Mm[r][c])); Mm[c],Mm[p]=Mm[p],Mm[c]
        for r in range(deg):
            if r!=c:
                fac=Mm[r][c]/Mm[c][c]
                for kk in range(c,deg+1): Mm[r][kk]-=fac*Mm[c][kk]
    sol=[Mm[i][deg]/Mm[i][i] for i in range(deg)]
    res=[b[kk]-sum(sol[j]*A[kk][j] for j in range(deg)) for kk in range(m)]
    rms=sqrt(sum(r*r for r in res)/m)
    return sol,rms
def mpmath_d(d,n): return d
for d in (3,4,5,6):
    ns=(400,800,1600,3200) if d<=4 else (400,800,1600)
    for n in ns:
        sol,rms=fit(d,n)
        print('  d=%d n=%4d: a=-c2*n=%.4f (pred %.4f)  c4*n^3=%+.5e (pred f4/24*n^3=%+.5e)  c3*n^2=%+.4e  rms=%.1e'%(
            d,n,-sol[1]*n,(d-2.0)/d,sol[3]*n**3,float((polygamma(3,n*d/2.0)-polygamma(3,mpf(int(round(n*d/(2*d-2))))))/24)*n**3,sol[2]*n**2,rms))
