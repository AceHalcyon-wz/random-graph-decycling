# research/r2075_saddle.py  (section E redo + relaxed/exact comparison)
import sys, itertools, math
from fractions import Fraction
from math import comb, factorial, log, lgamma
import mpmath as mp
mp.mp.dps=60

def egf_W_mp(k,d):
    N=k
    T=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1):
        T[i]=mp.mpf(comb(i*(d-1),i-1))/(i*mp.mpf(factorial(d-1))**i)
    def mul(A,B):
        C=[mp.mpf(0)]*(N+1)
        for i in range(N+1):
            if A[i]==0: continue
            for j in range(N+1-i):
                if B[j]!=0: C[i+j]+=A[i]*B[j]
        return C
    def pw(A,p):
        R=[mp.mpf(1)]+[mp.mpf(0)]*N
        for _ in range(p): R=mul(R,A)
        return R
    op=[mp.mpf(1)]+[mp.mpf(0)]*N
    for i in range(1,N+1): op[i]=T[i]
    P=pw(op,d-2)
    w=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1): w[i]=P[i-1]/mp.mpf(factorial(d-2))
    U=[mp.mpf(0)]*(N+1)
    wp=[mp.mpf(1)]+[mp.mpf(0)]*N
    for l in range(1,N+1):
        wp=mul(wp,w)
        if l>=3:
            for i in range(N+1): U[i]+=wp[i]/(2*l)
    R=[mp.mpf(1)]+[mp.mpf(0)]*N
    term=[mp.mpf(1)]+[mp.mpf(0)]*N
    for q in range(1,N+1):
        term=mul(term,U)
        for i in range(N+1): R[i]+=term[i]/mp.mpf(factorial(q))
    return R[N]*mp.mpf(factorial(k))

def zinf(d): return (d-2)**(d-2)/(d*(d-1)**(d-1))
def zc(d): return factorial(d-2)*((d-2)/(d-1))**(d-2)
def Hf(x): return -x*log(x)-(1-x)*log(1-x)
def c_of(d):
    rho=d/(2*d-2)
    return Hf(rho)+(d-2)*rho*log((d-2)*rho)+rho*log(rho)-0.5*d*log(d)+rho*log(1/zinf(d))

def lnEX_relaxed(d,n):
    k=d*n//(2*d-2); M=(d-2)*k
    W=egf_W_mp(k,d)
    lnW=float(mp.log(W))
    lnC=float(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1))
    lnM=float(lgamma(M+1))
    lnG=float(lgamma(d*n+1)-lgamma(d*n//2+1)-(d*n//2)*log(2))  # ln((dn)!/...) wrong; fix below
    # ln((dn-1)!!) = ln((dn)!/(2^{dn/2}(dn/2)!))
    lnGf=float(lgamma(d*n+1)-lgamma(d*n//2+1)-(d*n//2)*log(2))
    lnpi=-((d*d-1)/4.0)
    return lnC+lnM+k*log(factorial(d))+lnW-lnGf-lnpi

print('=== (E) relaxed simple-side count: slope vs c_d and ln n coefficient ===')
for d in (4,3):
    print(' d=%d  c_d=%+.9f'%(d,c_of(d)))
    for k in (24,48,96,144,192,240):
        n=Fraction(2*d-2,d)*k
        if n.denominator!=1: continue
        n=int(n)
        lnEX=lnEX_relaxed(d,n)
        res=lnEX-c_of(d)*n
        print('   n=%4d k=%3d lnEX=%10.4f lnEX/n=%.6f resid=%9.4f resid+0.25ln n=%9.4f'%(
            n,k,lnEX,lnEX/n,res,res+0.25*log(n)))

print()
print('=== (F) relaxed vs exact at the four exact points (constant-factor diagnostics) ===')
exact={(3,4):4.0,(4,6):3.0,(3,8):8704/553,(4,9):1596/271}
for (d,n),ex in exact.items():
    r=lnEX_relaxed(d,n)
    print(' d=%d n=%2d relaxed=%.6f exact=%.6f log-ratio=%.6f'%(d,n,r,ex,r-log(ex)))
