# research/r2084_pieces2.py : diagnose the sqrt(n) residual in the relaxed count
import math
from math import comb, factorial, log, lgamma
import mpmath as mp
mp.mp.dps=50
def zc(d): return factorial(d-2)*((d-2)/(d-1))**(d-2)
def series_pow_bin(A,p,N):
    def mul(X,Y):
        C=[mp.mpf(0)]*(N+1)
        for i in range(N+1):
            if X[i]==0: continue
            xi=X[i]
            for j in range(N+1-i):
                if Y[j]!=0: C[i+j]+=xi*Y[j]
        return C
    result=[mp.mpf(1)]+[mp.mpf(0)]*N; base=A[:]; q=p
    while q>0:
        if q&1: result=mul(result,base)
        base=mul(base,base); q>>=1
    return result
def pieces(d,n):
    k=d*n//(2*d-2); M=(d-2)*k; N=k
    T=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1):
        T[i]=mp.mpf(comb(i*(d-1),i-1))/(i*mp.mpf(factorial(d-1))**i)
    op=[mp.mpf(1)]+[mp.mpf(0)]*N
    for i in range(1,N+1): op[i]=T[i]
    P=series_pow_bin(op,d-2,N); fac=mp.mpf(factorial(d-2))
    w=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1): w[i]=P[i-1]/fac
    r=[mp.mpf(0)]*(N+1); r[0]=mp.mpf(1)
    for i in range(1,N+1):
        s=mp.mpf(0)
        for j in range(1,i+1): s+=w[j]*r[i-j]
        r[i]=s
    wp=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1): wp[i-1]=i*w[i]
    def mul(X,Y):
        C=[mp.mpf(0)]*(N+1)
        for i in range(N+1):
            if X[i]==0: continue
            for j in range(N+1-i):
                if Y[j]!=0: C[i+j]+=X[i]*Y[j]
        return C
    w2=mul(w,w); A=mul(w2,wp); B=mul(A,r); v=[B[i]/2 for i in range(N+1)]
    h=[mp.mpf(0)]*(N+1); h[0]=mp.mpf(1)
    for i in range(1,N+1):
        s=mp.mpf(0)
        for j in range(1,i+1): s+=j*v[j]*h[i-j]
        h[i]=s/mp.mpf(i)
    lnh=mp.log(h[N]); lnhk=lnh+mp.log(mp.mpf(factorial(k)))
    lnC=mp.mpf(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1))
    lnM=mp.mpf(lgamma(M+1))
    lnG=mp.mpf(lgamma(d*n+1)-lgamma(d*n//2+1)-(d*n//2)*log(2))
    return dict(n=n,k=k,M=M,lnC=float(lnC),lnM=float(lnM),lnkfac=float(mp.log(mp.mpf(factorial(k)))),
                lnh=float(lnh),lnG=float(lnG),z=zc(d),
                asym_lnh=float(-k*log(zc(d))-0.75*log(k)))
print('d=4: z_c=%.12f  ln z_c=%.12f'%(zc(4),log(zc(4))))
for n in (24,96,384,1536,2400):
    p=pieces(4,n)
    lnEX=p['lnC']+p['lnM']+p['k']*log(24)+ (p['lnkfac']+p['lnh']) - p['lnG'] + (16-1)/4.0
    print('n=%4d k=%4d lnEX=%10.4f rate=%.6f | lnC/n=%.5f lnM/n=%.5f kln24/n=%.5f lnW/n=%.5f lnG/n=%.5f'%(
        n,p['k'],lnEX,lnEX/n,p['lnC']/n,p['lnM']/n,p['k']*log(24)/n,(p['lnkfac']+p['lnh'])/n,p['lnG']/n))
    print('        lnh vs asym (-k ln z - 0.75 ln k): %.4f vs %.4f  diff=%.4f'%(p['lnh'],p['asym_lnh'],p['lnh']-p['asym_lnh']))
