import sys, math, json, time
sys.path.insert(0,'research'); sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import cnt_deg, log_dfact, p_CM
from itertools import product
from collections import defaultdict
from math import comb
def cross_fixed(d,n,m):
    start=tuple([n-m]+[0]*d); cur={start:1}
    for step in range(m):
        nxt=defaultdict(int)
        for st,mult in cur.items():
            for t in product(*[range(0,min(st[k],d)+1) for k in range(d)]):
                if sum(t)!=d: continue
                w=1
                for k in range(d):
                    w*=comb(st[k],t[k])
                    if w==0: break
                if w==0: continue
                ns=[st[k]-t[k] for k in range(d)]+[st[d]]
                for k in range(d-1): ns[k+1]+=t[k]
                nxt[tuple(ns)]+=mult*w
        cur=dict(nxt)
    tot=0
    for st,mult in cur.items():
        deg=[]
        for k in range(d+1): deg += [d-k]*st[k]
        tot += mult*cnt_deg(tuple(deg))
    return tot
out=[]
for (d,n) in [(3,24),(5,24),(6,20),(4,21),(4,24)]:
    t0=time.time(); Ntot=cnt_deg(tuple([d]*n)); t1=time.time()
    k=(d*n)//(2*d-2); m=n-k
    Nc=cross_fixed(d,n,m); t2=time.time()
    p=p_CM(d,n,m); Ecm=comb(n,m)*p; Es=comb(n,m)*Nc/Ntot; R=Es/Ecm
    pi=math.exp(math.log(Ntot)+n*math.lgamma(d+1)-log_dfact(d*n))
    out.append(dict(d=d,n=n,m=m,Ntot=str(Ntot),Ecm=Ecm,Es=Es,R=R,pi=pi,lnpi=-math.log(pi),lnP1=-math.log(R*pi),tc=t1-t0,tx=t2-t1))
    print('d=%d n=%2d m=%2d Es=%.6f Ecm=%.6f R=%.6f pi=%.8f -lnpi=%.5f -lnP1=%.5f [cnt %.1fs cross %.1fs]'%(d,n,m,Es,Ecm,R,pi,-math.log(pi),-math.log(R*pi),t1-t0,t2-t1),flush=True)
json.dump(out,open('logs/r1686_exactR_fixed2.json','w'),indent=1)
print('DONE')
