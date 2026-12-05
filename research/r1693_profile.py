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
r_inf={3:0.127424,4:0.348832,5:0.602327,6:0.873309}
b_of={3:0.25,4:1/3,5:0.375,6:0.4}
rows=[]
for d in (4,3):
    for n in ([120,240,480,960] if d==4 else [200,400,800]):
        k=(d*n)//(2*d-2); m=n-k
        prof=[]
        for u in [0.02,0.04,0.0625,0.09,0.115,0.14,0.2,0.25,0.3,0.36,0.44]:
            t=int(round(m*math.sqrt(u)))
            if t<0 or t>m or n-2*m+t<0: continue
            lq=logQ(n,d,m,t)
            if lq is None: continue
            prof.append((u,(logw(n,m,t)+lq)/n))
        mx=max(p[1] for p in prof); umax=[p[0] for p in prof if p[1]==mx][0]
        rows.append(dict(d=d,n=n,umax=umax,maxexp=2*r_inf[d],diff=mx-2*r_inf[d],b2=b_of[d]**2,
                         prof=[(round(u,4),round(v,6)) for u,v in prof]))
        print('d=%d n=%4d  u*=%6.4f (b^2=%.4f)  max(Phi)-2r_inf=%.6f'%(d,n,umax,b_of[d]**2,mx-2*r_inf[d]),flush=True)
        print('   profile:',' '.join('%s:%.4f'%(u,v) for u,v in prof),flush=True)
json.dump(rows,open('logs/r1693_profile.json','w'),indent=1)
print('DONE')
