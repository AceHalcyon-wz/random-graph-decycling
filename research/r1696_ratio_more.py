import sys, json
from math import lgamma, log, exp
sys.stdout.reconfigure(encoding='utf-8')
LOG2=log(2.0)
def log_dfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LOG2-lgamma(mm//2+1)
def lse(vals):
    m=max(vals); return m+log(sum(exp(v-m) for v in vals))
def logQ(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=s1; s0=d*R
    jlo=max(0,(s1+s2+s3-s0+1)//2); jhi=min(s1,s3)
    vals=[]
    for j in range(jlo,jhi+1):
        Rj=s1+s2+s3-2*j
        if (s0-Rj)%2: continue
        vals.append(lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)
                    +lgamma(s0+1)-lgamma(s0-Rj+1)+log_dfact(s0-Rj))
    if not vals: return None
    return lse(vals)-log_dfact(d*n)
def logw(n,m,t):
    return (lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
def asym(d,n):
    k=(d*n)//(2*d-2); m=n-k
    vals=[]; wsum=0.0; tsum=0.0
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        lq=logQ(n,d,m,t)
        if lq is None: continue
        vals.append(logw(n,m,t)+lq)
    lnEX2=lse(vals)
    lnEX=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m)-log_dfact(d*n))
    return lnEX2-2*lnEX, (lnEX2-2*lnEX)/n, lnEX2, lnEX
for d,ns in [(4,[300,450,600,900]),(3,[320,400,600,800]),(5,[960,1200,1440]),(6,[960,1200,1440])]:
    for n in ns:
        lr,lrn,e2,ex=asym(d,n)
        print('d=%d n=%5d lnratio=%.6f lnratio/n=%.7f lnEX2=%.4f lnEX=%.4f'%(d,n,lr,lrn,e2,ex),flush=True)