import sys, math, json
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
def H(x): return -x*log(x)-(1-x)*log(1-x) if 0<x<1 else 0.0
b_of={3:1/4,4:1/3,5:3/8,6:2/5}
r_inf={3:0.127424,4:0.348832,5:0.602327,6:0.873309}
rows=[]
for d in (5,6):
    for n in (120,240,480,960):
        k=(d*n)//(2*d-2); m=n-k
        prof=[]
        for uu in [0.1,0.2,0.3,0.4,0.5,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0]:
            t=int(round(m*math.sqrt(uu)))
            if t>m or n-2*m+t<0: continue
            lq=logQ(n,d,m,t)
            if lq is None: continue
            prof.append(((t/m)**2,(logw(n,m,t)+lq)/n))
        mx=max(p[1] for p in prof); umax=[p[0] for p in prof if p[1]==mx][0]
        ref=2*(H(b_of[d])-r_inf[d])
        rows.append(dict(d=d,n=n,umax=umax,maxexp=mx,ref2=ref,gamma=mx-ref,tstar_n=math.sqrt(umax)*m/n,
                         prof=[(round(u,4),round(v,5)) for u,v in prof]))
        print('d=%d n=%4d u*=%.4f t*/n=%.4f maxPhi=%.5f 2(H-r)=%.5f gamma=%.5f'%(d,n,umax,math.sqrt(umax)*m/n,mx,ref,mx-ref),flush=True)
        print('  ',' '.join('%.2f:%.4f'%(u,v) for u,v in prof),flush=True)
json.dump(rows,open('logs/r1695_profile56.json','w'),indent=1)
print('DONE')