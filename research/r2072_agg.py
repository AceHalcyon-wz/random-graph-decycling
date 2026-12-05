# -*- coding: utf-8 -*-
import sys, math
from math import log, lgamma, sqrt, exp
sys.stdout.reconfigure(encoding='utf-8')
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def lnfact(x): return lgamma(x+1)
def ln_dbld_odd(x): return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
def lEY(d,n,l):
    k=int(round(n*d/(2*d-2))); s=k-l; m=l*(d-2); w=d*(d-1)
    A=lnfact(n)+lnfact((d-2)*k)-log(2.0)-lnfact(n-k)-ln_dbld_odd(d*n)
    return A-log(l)+log(m)-log(s)+(k-l)*log(d)+l*log(w)+lnC(d*n/2.0-l-1, k-l-1)
def lsum(d,n):
    k=int(round(n*d/(2*d-2))); ls=[l for l in range(3,min(k//3,int(4*sqrt(n))+50))]
    v=[lEY(d,n,l) for l in ls]; mx=max(v)
    return mx+log(sum(exp(x-mx) for x in v))
def solve(M,v):
    n=len(M); Mm=[M[i][:]+[v[i]] for i in range(n)]
    for c in range(n):
        p=max(range(c,n),key=lambda r:abs(Mm[r][c])); Mm[c],Mm[p]=Mm[p],Mm[c]
        for r in range(n):
            if r!=c:
                f=Mm[r][c]/Mm[c][c]
                for kk in range(c,n+1): Mm[r][kk]-=f*Mm[c][kk]
    return [Mm[i][n]/Mm[i][i] for i in range(n)]
def fit(d,ns,func):
    ys=[(n,func(d,n)) for n in ns]
    m=len(ys); A=[[n,-log(n),1.0] for n,_ in ys]; b=[y for _,y in ys]
    M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(3)] for i in range(3)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(3)]
    sol=solve(M,v)
    res=[b[k]-sum(sol[j]*A[k][j] for j in range(3)) for k in range(m)]
    return sol,sqrt(sum(r*r for r in res)/m)
print('=== aggregation exponent a_agg (exact law) ===')
for d in (3,4,5,6):
    ns=[200,400,800,1600,3200,6400,12800] if d in (3,4) else [200,400,800,1600,3200,6400]
    for w in (ns[-4:],ns):
        sol,rms=fit(d,w,lsum)
        print('  d=%d window %5d..%5d: c=%.6f a_agg=%.4f rms=%.1e'%(d,w[0],w[-1],sol[0],-sol[1],rms))
print()
print('=== fixed-l exponent (l=3) ===')
for d in (3,4):
    ns=[200,400,800,1600,3200,6400,12800]
    for w in (ns[-4:],ns):
        sol,rms=fit(d,w,lambda dd,nn: lEY(dd,nn,3))
        print('  d=%d window %5d..%5d: c=%.6f a_fixed=%.4f rms=%.1e'%(d,w[0],w[-1],sol[0],-sol[1],rms))
