# -*- coding: utf-8 -*-
import sys, math, json, time
from math import lgamma, log, exp, sqrt
sys.stdout.reconfigure(encoding='utf-8')
LOG2=log(2.0)
def log_dfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LOG2-lgamma(mm/2+1)
def lse(vals):
    m=max(vals); return m+log(sum(exp(v-m) for v in vals))
def logQ(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=s1; s0=d*R
    if s1<0 or s0<0 or R<0: return None
    jlo=max(0,(s1+s2+s3-s0+1)//2); jhi=min(s1,s3)
    vals=[]
    for j in range(jlo,jhi+1):
        Rj=s1+s2+s3-2*j
        if (s0-Rj)%2: continue
        vals.append(lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)
                    +lgamma(s0+1)-lgamma(s0-Rj+1)+log_dfact(s0-Rj))
    if not vals: return None
    mx=max(vals); return mx+log(sum(exp(v-mx) for v in vals))-log_dfact(d*n)
def analyze(n,d):
    k=(d*n)//(2*d-2); m=n-k
    logEX=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m))-log_dfact(d*n)
    terms=[]
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        lq=logQ(n,d,m,t)
        if lq is None: continue
        lNt=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
        terms.append((t,lNt+lq))
    lmax=max(x[1] for x in terms)
    logEX2=lmax+log(sum(exp(x[1]-lmax) for x in terms))
    wts=[exp(x[1]-lmax) for x in terms]; S=sum(wts); wts=[x/S for x in wts]
    tm=sum(x[0]*p for x,p in zip(terms,wts)); tv=sum((x[0]-tm)**2*p for x,p in zip(terms,wts))
    return dict(n=n,d=d,m=m,logEX=logEX,logEX2=logEX2,ratio=exp(logEX2-2*logEX),
                lr=(logEX2-2*logEX)/n,tm=tm,tsd=sqrt(tv),
                logEX_per_n=logEX/n,logEX2_per_n=logEX2/n)
t0=time.time()
pred={7:0.488983048,8:0.767272726}
for d,ns in [(7,[84,168,336]),(8,[112,224])]:
    for n in ns:
        r=analyze(n,d)
        print('d=%d n=%3d  lnratio/n=%.6f (pred %.6f)  t/n=%.4f sd/n=%.5f  logEX/n=%.6f [%.1fs]'%(
            d,n,r['lr'],pred[d],r['tm']/n,r['tsd']/n,r['logEX_per_n'],time.time()-t0),flush=True)
        print('       detail: logEX2/n=%.6f  ratio=%.4e  m=%d'%(r['logEX2_per_n'],r['ratio'],r['m']))
json.dump({},open('logs/r1807_d78.json','w'))
print('DONE')
