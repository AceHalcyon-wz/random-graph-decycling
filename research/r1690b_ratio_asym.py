import sys, math, json, time
from math import lgamma, log, exp
sys.stdout.reconfigure(encoding='utf-8')
LOG2=log(2.0)
def log_dfact(mm):
    assert mm%2==0 and mm>=0, mm
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LOG2-lgamma(mm/2+1)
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
def analyze(n,d):
    k=(d*n)//(2*d-2); m=n-k
    logEX=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m)-log_dfact(d*n))
    lNt_tab={t:(lgamma(n+1)-lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))-lgamma(n-2*m+t+1) for t in range(0,m+1)}
    terms=[]
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        lq=logQ(n,d,m,t)
        if lq is None: continue
        terms.append((t,lNt_tab[t]+lq))
    lmax=max(x[1] for x in terms)
    logEX2=lmax+log(sum(exp(x[1]-lmax) for x in terms))
    ratio=exp(logEX2-2*logEX)
    w=[exp(x[1]-lmax) for x in terms]; s=sum(w); w=[x/s for x in w]
    ts=[x[0] for x in terms]
    tmean=sum(t*p for t,p in zip(ts,w)); tvar=sum((t-tmean)**2*p for t,p in zip(ts,w))
    return dict(n=n,d=d,k=k,m=m,ratio=ratio,tmean=tmean,tsd=math.sqrt(tvar),lnex=(logEX2-2*logEX))
out=[]; t0=time.time()
for d,step,ns in [(4,3,list(range(12,121,3))+list(range(126,601,6))),
                  (3,4,list(range(12,161,4))+list(range(168,801,8))),
                  (5,8,list(range(16,241,8))),
                  (6,5,list(range(15,201,5)))]:
    for n in ns:
        if (d*n)%(2*d-2): continue
        rec=analyze(n,d); out.append(rec)
        if n%60==0 or n<40:
            print('d=%d n=%3d ratio=%.6f lnratio=%.5f t/n=%.5f sd/sqrtn=%.4f [%.1fs]'%(d,n,rec['ratio'],rec['lnex'],rec['tmean']/n,rec['tsd']/math.sqrt(n),time.time()-t0),flush=True)
json.dump(out,open('logs/r1690b_ratio_asym.json','w'),indent=1)
print('DONE',time.time()-t0)
