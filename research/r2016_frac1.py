# -*- coding: utf-8 -*-
# r2016_frac1.py : CM 侧单分量份额 frac1 = EX^1/EX^total 精确值与幂指数
import sys, math, json
sys.path.insert(0,'research')
from r2008_set import solve, tau_coefs, mul, pow_small
from mpmath import mp, mpf, log, exp, loggamma
mp.dps=60
def solve2(d,n):
    k=n*d//(2*d-2); K=k
    tau=[mpf(0)]+tau_coefs(d,K)
    one_plus=[mpf(1)]+tau[1:]
    p=pow_small(one_plus,d-2,K)
    s=[mpf(0)]*(K+1)
    for m in range(1,K+1): s[m]=mpf(d*(d-1))*p[m-1]
    D=[mpf(0)]*(K+1); D[0]=mpf(1)
    for m in range(1,K+1): D[m]=sum(s[i]*D[m-i] for i in range(1,m+1))
    sp=[mpf(m)*s[m] for m in range(1,K+1)]+[mpf(0)]
    spD=mul(sp,D,K)
    L=[mpf(0)]*(K+1)
    for m in range(1,K+1): L[m]=-spD[m-1]/mpf(m)
    W=[-L[m]/2 for m in range(K+1)]
    B=[mpf(0)]*(K+1); B[0]=mpf(1)
    for m in range(1,K+1):
        B[m]=sum(mpf(i)*W[i]*B[m-i] for i in range(1,m+1))/mpf(m)
    return k, W[k], B[k]
print('--- frac1 validation (d=4) ---')
for n in (6,9,12,15,18,21,24,30,36,48,60):
    k,Wk,Bk=solve2(4,n)
    print('n=%2d frac1=%.4f  single=%.4f total=%.4f'%(n,float(Wk/Bk),float(Wk),float(Bk)))
print('--- exponent fit ---')
res={}
for d in (4,3):
    rows=[]
    for n in range((12 if d==4 else 16), (12 if d==4 else 16)+1, 1):
        pass
    ns=[12,15,18,21,24,30,36,48,60,72,96,120,156,192,240,300] if d==4 else [16,20,24,28,32,40,52,64,88,112,148,184,220,256]
    for n in ns:
        k,Wk,Bk=solve2(d,n); rows.append((n,float(Wk/Bk),float(log(Wk)),float(log(Bk))))
    res[d]=rows
    for n,f,lw,lb in rows:
        print('d=%d n=%3d frac1=%.5f  ln frac1=%+.4f  ln frac1 +0.25 ln n=%.4f'%(d,n,f,math.log(f),math.log(f)+0.25*math.log(n)))
    # fit ln frac1 = a + p ln n
    m=len(rows); xs=[[math.log(r[0]),1.0] for r in rows]; ys=[math.log(r[1]) for r in rows]
    A=[[sum(x[i]*x[j] for x in xs) for j in range(2)] for i in range(2)]
    b=[sum(xs[i][a]*ys[i] for i in range(m)) for a in range(2)]
    det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    p_=(b[0]*A[1][1]-A[0][1]*b[1])/det; a_=(A[0][0]*b[1]-b[0]*A[1][0])/det
    rms=(sum((ys[i]-(a_+p_*xs[i][0]))**2 for i in range(m))/m)**0.5
    print('d=%d  frac1 ~ n^%.4f  (a=%.3f rms=%.4f)'%(d,p_,a_,rms))
json.dump({str(d):res[d] for d in res},open('logs/r2016_frac1.json','w'))
