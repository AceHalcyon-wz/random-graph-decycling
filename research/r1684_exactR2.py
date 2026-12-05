import sys, math, time, json
sys.path.insert(0,'research'); sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import cnt_deg, log_dfact, p_CM
from functools import lru_cache
from itertools import product
from collections import defaultdict
from math import comb

def cross_count_fixed(d,n,m):
    ncols=n-m
    start=tuple([ncols]+[0]*d)
    cur={start:1}
    for step in range(m):
        nxt=defaultdict(int)
        for st,mult in cur.items():
            # a column with used degree k<d has free stubs; k==d cannot take any more edge
            rngs=[range(0,min(st[k],d)+1) for k in range(d)]
            for t in product(*rngs):
                if sum(t)!=d: continue
                w=1
                for k in range(d): w*=comb(st[k],t[k])
                if w==0: continue
                ns=[st[k]-t[k] for k in range(d)]+[st[d]]
                for k in range(d-1):
                    ns[k+1]+=t[k]
                nxt[tuple(ns)]+=mult*w
        cur=dict(nxt)
    tot=0
    for st,mult in cur.items():
        deg=[]
        for k in range(d+1): deg += [d-k]*st[k]
        tot += mult*cnt_deg(tuple(deg))
    return tot

def R_of(d,n):
    k=(d*n)//(2*d-2); m=n-k
    t0=time.time(); Ntot=cnt_deg(tuple([d]*n)); t1=time.time()
    Nc=cross_count_fixed(d,n,m); t2=time.time()
    p=p_CM(d,n,m); Ecm=comb(n,m)*p; Es=comb(n,m)*Nc/Ntot
    return dict(d=d,n=n,k=k,m=m,Ntot=str(Ntot),Ecm=Ecm,Es=Es,R=Es/Ecm,t_cnt=t1-t0,t_cross=t2-t1)

print('--- validation points (m<=d, unaffected by fix) ---')
for (d,n,want) in [(4,6,3.0),(3,8,16.0),(4,9,6.0),(4,12,None),(5,8,None),(6,10,None)]:
    r=R_of(d,n)
    print('d=%d n=%d m=%d Es=%.6f Ecm=%.6f R=%.6f (cnt %.1fs)'%(d,n,r['m'],r['Es'],r['Ecm'],r['R'],r['t_cnt']))
print('--- fixed points where m>d (bug used to inflate) ---')
for (d,n) in [(4,15),(4,18),(3,16),(3,20),(5,16),(6,15),(6,20)]:
    r=R_of(d,n)
    print('d=%d n=%2d m=%d Es=%.6f Ecm=%.6f R=%.6f'%(d,n,r['m'],r['Es'],r['Ecm'],r['R']))
json.dump({'note':'fixed cross_count: columns in class d cannot receive edges'},open('logs/r1684_fix.json','w'),indent=1)
