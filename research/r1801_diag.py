import sys, math
from math import lgamma, log, exp
sys.stdout.reconfigure(encoding='utf-8')
LOG2=log(2.0)
def log_dfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LOG2-lgamma(mm/2+1)
def lse(vals):
    m=max(vals); return m+log(sum(exp(v-m) for v in vals))
def logQ(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=s1; s0=d*R
    jlo=max(0,(s1+s2+s3-s0+1)//2); jhi=min(s1,s3)
    vals=[]; argw=None
    for j in range(jlo,jhi+1):
        Rj=s1+s2+s3-2*j
        if (s0-Rj)%2: continue
        vals.append(lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)
                    +lgamma(s0+1)-lgamma(s0-Rj+1)+log_dfact(s0-Rj))
    if not vals: return None,None,None
    mx=max(vals); i=vals.index(mx)
    return mx+log(sum(exp(v-mx) for v in vals))-log_dfact(d*n), i+jlo, (jlo,jhi)

def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)

def asym(n,d,t,j):
    """full asymptotic incl log n terms, for log Q(t) (not divided by n)"""
    m=n-(d*n)//(2*d-2); tau=t/n; w=j/n
    sig=d*(m/n-tau); rho=d*(1-2*(m/n)+tau); r=2*sig+d*tau-2*w; lam=rho-r
    val = 2*sig*n*Hf(w/sig)                      # C(s,j)^2 entropy part (x n)
    val += - log(2*math.pi*sig*n*(w/sig)*(1-w/sig))   # its Stirling correction (two, halved: 2 * -0.5 log)
    val += rho*n*Hf(r/rho) - 0.5*log(2*math.pi*rho*n*(r/rho)*(1-r/rho))
    val += r*n*log(r*n) - r*n + 0.5*log(2*math.pi*r*n)
    val += 0.5*lam*n*(log(lam*n)-1) + 0.5*LOG2
    val += -0.5*d*n*(log(d*n)-1) - 0.5*LOG2
    return val

for (d,n,t) in [(4,200,22),(4,600,68),(4,1800,203),(3,200,30)]:
    k=(d*n)//(2*d-2); m=n-k
    lq,j,jr=logQ(n,d,m,t)
    print('d=%d n=%d m=%d t=%d (tau=%.4f) j=%d range=%s'%(d,n,m,t,t/n,j,jr))
    print('   exact logQ/n = %.8f   asym/n = %.8f'%(lq/n, asym(n,d,t,j)/n))
    print('   log-n coeff = %.6f  (-w = %.6f,  r+lam/2-d/2=%.6f)'%( (asym(n,d,t,j)-  (asym(n,d,t,j)-0)) /1 , -(j/n), 0))
    print('   diff*n = %.6f'%(lq-asym(n,d,t,j)))
