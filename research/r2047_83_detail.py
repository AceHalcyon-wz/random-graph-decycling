# -*- coding: utf-8 -*-
# r2047_83_detail.py : (8,3) 完全枚举细节（快）
import sys,json,itertools,time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,r'D:/Users/15272/Desktop/AI4MATH/research')
from r2042_simple_exact import iter_regular
n,d=8,3; k=6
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
    for v in la: r=find(v); cnt[r]=cnt.get(r,0)+1
    for v in la:
        nb=adj[v]; c=0
        for w in la: c+=(nb>>w&1)
        r=find(v); ec[r]=ec.get(r,0)+c
    return [(cnt[r],ec[r]//2) for r in cnt]
G=0; Xrawh={}; Xpfh={}; cdist={}; badh={}
for adj in iter_regular(n,d):
    G+=1
    xr=0; xp=0; bad=0
    for (A,m) in subs:
        e=0
        for v in A: e+=(adj[v]&m).bit_count()
        e//=2
        if e==k:
            xr+=1; cs=comps(adj,A)
            if all(ee==vv for vv,ee in cs):
                xp+=1; cdist[len(cs)]=cdist.get(len(cs),0)+1
            else: bad+=1
    Xrawh[xr]=Xrawh.get(xr,0)+1; Xpfh[xp]=Xpfh.get(xp,0)+1; badh[bad]=badh.get(bad,0)+1
def mom(h):
    tot=sum(h.values()); m1=sum(int(a)*b for a,b in h.items())/tot; m2=sum(int(a)**2*b for a,b in h.items())/tot
    return m1,m2,m2/(m1*m1)
print('G',G)
print('Xraw',mom(Xrawh),'Xpf',mom(Xpfh),'bad',mom(badh)[0])
print('Xrawh',dict(sorted(Xrawh.items())))
print('Xpfh',dict(sorted(Xpfh.items())))
print('cdist',dict(sorted(cdist.items())))
json.dump(dict(G=G,Xrawh=Xrawh,Xpfh=Xpfh,badh=badh,cdist=cdist,momXraw=mom(Xrawh),momXpf=mom(Xpfh)),
          open(r'D:/Users/15272/Desktop/AI4MATH/logs/r2047_83_detail.json','w'))
