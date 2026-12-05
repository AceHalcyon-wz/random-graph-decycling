# research/r2076_big.py : large-k evaluation of the relaxed simple-side count via ODE recurrence
import sys, math
from math import comb, factorial, log, lgamma
import mpmath as mp
mp.mp.dps=50

def series_pow_bin(A,p,N):
    # (A)^p with A[0] arbitrary, truncated
    R=[mp.mpf(0)]*(N+1); R[0]=A[0]**p
    # use log-exp? simple binary exponentiation
    def mul(X,Y):
        C=[mp.mpf(0)]*(N+1)
        for i in range(N+1):
            if X[i]==0: continue
            xi=X[i]
            for j in range(N+1-i):
                if Y[j]!=0: C[i+j]+=xi*Y[j]
        return C
    # exponentiation by squaring on integer p>=0
    result=[mp.mpf(1)]+[mp.mpf(0)]*N
    base=A[:]
    q=p
    while q>0:
        if q&1: result=mul(result,base)
        base=mul(base,base); q>>=1
    return result

def relaxed_logEX(d,n):
    k=d*n//(2*d-2)
    if d*n%(2*d-2)!=0: return None
    M=(d-2)*k
    N=k
    # T coefficients (Lagrange)
    T=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1):
        T[i]=mp.mpf(comb(i*(d-1),i-1))/(i*mp.mpf(factorial(d-1))**i)
    op=[mp.mpf(1)]+[mp.mpf(0)]*N
    for i in range(1,N+1): op[i]=T[i]
    P=series_pow_bin(op,d-2,N)
    w=[mp.mpf(0)]*(N+1)
    fac=mp.mpf(factorial(d-2))
    for i in range(1,N+1): w[i]=P[i-1]/fac
    # r = 1/(1-w)
    r=[mp.mpf(0)]*(N+1); r[0]=mp.mpf(1)
    for i in range(1,N+1):
        s=mp.mpf(0)
        for j in range(1,i+1): s+=w[j]*r[i-j]
        r[i]=s
    # wp = w'
    wp=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1): wp[i-1]=i*w[i]
    # w2
    w2=[mp.mpf(0)]*(N+1)
    for i in range(N+1):
        for j in range(N+1-i):
            w2[i+j]+=w[i]*w[j]
    def mul(X,Y):
        C=[mp.mpf(0)]*(N+1)
        for i in range(N+1):
            if X[i]==0: continue
            for j in range(N+1-i):
                if Y[j]!=0: C[i+j]+=X[i]*Y[j]
        return C
    A=mul(w2,wp)
    B=mul(A,r)
    v=[B[i]/2 for i in range(N+1)]
    # h = exp(integral v) => h_0=1, h_n = (1/n) sum_{j=1}^n j v_j h_{n-j}
    h=[mp.mpf(0)]*(N+1); h[0]=mp.mpf(1)
    for i in range(1,N+1):
        s=mp.mpf(0)
        for j in range(1,i+1): s+=j*v[j]*h[i-j]
        h[i]=s/mp.mpf(i)
    lnW=mp.log(h[N])+mp.log(mp.mpf(factorial(k)))
    lnC=mp.mpf(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1))
    lnM=mp.mpf(lgamma(M+1))
    lnG=mp.mpf(lgamma(d*n+1)-lgamma(d*n//2+1)-(d*n//2)*log(2))
    lnpi=-((d*d-1)/4.0)
    return float(lnC+lnM+k*log(factorial(d))+lnW-lnG-mp.mpf(lnpi))

def zinf(d): return (d-2)**(d-2)/(d*(d-1)**(d-1))
def Hf(x): return -x*log(x)-(1-x)*log(1-x)
def c_of(d):
    rho=d/(2*d-2)
    return Hf(rho)+(d-2)*rho*log((d-2)*rho)+rho*log(rho)-0.5*d*log(d)+rho*log(1/zinf(d))

print('check vs rational small case: d=4 k=6 -> W=7375/288=%.12f'%(7375/288))
for d in (4,3):
    print('--- d=%d  c_d=%+.9f'%(d,c_of(d)))
    ns=[24,48,96,192,384,768,1152,1536,1920,2400] if d==4 else [32,64,128,256,512,768,1024,1536,2048,3072]
    rows=[]
    for n in ns:
        v=relaxed_logEX(d,n)
        if v is None: continue
        rows.append((n,v))
        print('  n=%5d lnEX/n=%.6f resid(lnEX-c_d n)=%9.4f'%(n,v/n,v-c_of(d)*n))
    # local slope of resid vs ln n
    print('  local slopes d resid / d ln n:')
    for i in range(1,len(rows)):
        n1,r1=rows[i-1]; n2,r2=rows[i]
        print('    [%d->%d] %.4f'%(n1,n2,(r2-r1)/(log(n2)-log(n1))))
