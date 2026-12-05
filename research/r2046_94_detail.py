# -*- coding: utf-8 -*-
# r2046_94_detail.py : (9,4) 完全枚举的细节：T3 分布、X_raw=X_raw(T3) 恒等式逐图检验、pf/非pf 分类
import sys,time,json,itertools
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,r'D:/Users/15272/Desktop/AI4MATH/research')
from r2042_simple_exact import iter_regular
n,d=9,4; k=6
subs=[(A,sum(1<<v for v in A)) for A in itertools.combinations(range(n),k)]
def comps(adj,A):
    la=A; par={v:v for v in la}
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for v in la:
        nb=adj[v]
        for w in la:
            if nb>>w&1:
                ra=find(v); rb=find(w)
                if ra!=rb: par[rb]=ra
    cnt={}; ec={}
    for v in la:
        r=find(v); cnt[r]=cnt.get(r,0)+1
    for v in la:
        nb=adj[v]; c=0
        for w in la: c+=(nb>>w&1)
        r=find(v); ec[r]=ec.get(r,0)+c
    return [ (cnt[r],ec[r]//2) for r in cnt ]
G=0; T3h={}; Xrawh={}; Xpfh={}; badh={}; cdist={}
t0=time.time()
for adj in iter_regular(n,d):
    G+=1
    # T3
    t3=0
    for v in range(n):
        nb=adj[v]; us=[u for u in range(n) if nb>>u&1]
        for a in range(len(us)):
            for b in range(a+1,len(us)):
                if (adj[us[a]]>>us[b])&1: t3+=1
    t3//=3
    T3h[t3]=T3h.get(t3,0)+1
    xr=0; xp=0; bad=0
    for (A,m) in subs:
        e=0
        for v in A: e+=(adj[v]&m).bit_count()
        e//=2
        if e==k:
            xr+=1
            cs=comps(adj,A)
            ispf=all(ee==vv for vv,ee in cs)
            if ispf:
                xp+=1
                cdist[len(cs)]=cdist.get(len(cs),0)+1
            else: bad+=1
    Xrawh[xr]=Xrawh.get(xr,0)+1; Xpfh[xp]=Xpfh.get(xp,0)+1; badh[bad]=badh.get(bad,0)+1
    if G%250000==0: print('G',G,'t',round(time.time()-t0,1),flush=True)
print('G',G,'secs',time.time()-t0)
def mom(h):
    tot=sum(h.values()); m1=sum(int(a)*b for a,b in h.items())/tot; m2=sum(int(a)**2*b for a,b in h.items())/tot
    return m1,m2,m2/(m1*m1)
print('T3  mean/ratio',mom(T3h))
print('Xraw mean/ratio',mom(Xrawh))
print('Xpf  mean/ratio',mom(Xpfh))
print('bad  mean',mom(badh)[0])
print('T3h',dict(sorted(T3h.items())))
print('Xrawh',dict(sorted(Xrawh.items())))
print('Xpfh',dict(sorted(Xpfh.items())))
print('cdist',dict(sorted(cdist.items())))
json.dump(dict(G=G,T3h=T3h,Xrawh=Xrawh,Xpfh=Xpfh,badh=badh,cdist=cdist,
               momT3=mom(T3h),momXraw=mom(Xrawh),momXpf=mom(Xpfh),mombad=mom(badh)),
          open(r'D:/Users/15272/Desktop/AI4MATH/logs/r2046_94_detail.json','w'))
