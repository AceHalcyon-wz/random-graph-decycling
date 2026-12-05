import sys, math, re, json, time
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

logs=''
for f in ['logs/r1675_exactR_big2.log','logs/r1675_exactR.log','logs/r1671_exactR.json']:
    try: logs+=open(f,encoding='utf-8',errors='replace').read()
    except Exception: pass
rows={}
for mm in re.finditer(r'd=(\d+) n=(\d+) k=(\d+) m=(\d+) Ntot=(\d+) EXcm=([\d.eE+-]+) EXsimple=([\d.eE+-]+) R_n=([\d.eE+-]+)',logs):
    d,n,Ntot=int(mm.group(1)),int(mm.group(2)),int(mm.group(5))
    rows[(d,n)]=Ntot
print('Ntot points available:',sorted(rows.keys()))
out=[]
for (d,n),Ntot in sorted(rows.items()):
    k=(d*n)//(2*d-2); m=n-k
    t0=time.time(); Nc=cross_fixed(d,n,m); dt=time.time()-t0
    p=p_CM(d,n,m); Ecm=comb(n,m)*p; Es=comb(n,m)*Nc/Ntot; R=Es/Ecm
    pi=math.exp(math.log(Ntot)+n*math.lgamma(d+1)-log_dfact(d*n))
    out.append(dict(d=d,n=n,m=m,Ntot=str(Ntot),Ncross=str(Nc),Ecm=Ecm,Es=Es,R=R,pi=pi,lnP1=-math.log(R*pi)))
    print('d=%d n=%2d m=%2d Es=%.6f R=%.6f  pi=%.8f -lnpi=%.5f -lnP1=%.5f  (%.1fs)'%(d,n,m,Es,R,pi,-math.log(pi),-math.log(R*pi),dt))
json.dump(out,open('logs/r1685_exactR_fixed.json','w'),indent=1)
