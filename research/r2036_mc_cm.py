# -*- coding: utf-8 -*-
# r2036_mc_cm.py : CM 下 pf 家族的蒙特卡洛一/二阶矩（与 r2035 精确结构求和对照）
import sys,time,json,itertools
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2036_mc_cm.json'
class Rng:
    def __init__(self,seed):
        self.s=seed & 0xFFFFFFFFFFFFFFFF
    def next(self):
        x=self.s
        x^=(x<<13)&0xFFFFFFFFFFFFFFFF
        x^=x>>7
        x^=(x<<17)&0xFFFFFFFFFFFFFFFF
        self.s=x
        return x
    def below(self,k):
        return self.next()%k
    def shuffle(self,a):
        for i in range(len(a)-1,0,-1):
            j=self.below(i+1); a[i],a[j]=a[j],a[i]

def scan_all(n,d,k):
    subs=list(itertools.combinations(range(n),k))
    def count(edges):
        X=0
        for A in subs:
            sa=set(A)
            par={v:v for v in A}
            def find(a):
                while par[a]!=a: par[a]=par[par[a]]; a=par[a]
                return a
            comps={}
            for (u,v) in edges:
                if u in sa and v in sa:
                    a=find(u); b=find(v)
                    if a!=b: par[b]=a
            for v in A: comps.setdefault(find(v),[0,0])
            for v in A: comps[find(v)][0]+=1
            for (u,v) in edges:
                if u in sa and v in sa: comps[find(u)][1]+=1
            ok=all(e==c for c,e in comps.values())
            if ok: X+=1
        return X
    return count

def mc(n,d,G,seed):
    rng=Rng(seed); k=n*d//(2*d-2); dn=n*d
    stubs=list(range(n))*d
    cnt=scan_all(n,d,k)
    t0=time.time(); S1=0; S2=0
    for gi in range(G):
        rng.shuffle(stubs)
        edges=[(stubs[i],stubs[i+1]) for i in range(0,dn,2)]
        X=cnt(edges); S1+=X; S2+=X*X
    EX=S1/G; EX2=S2/G
    return dict(n=n,d=d,k=k,G=G,EX=EX,EX2=EX2,ratio=EX2/(EX*EX) if EX>0 else None,
                sem_ratio=None,secs=round(time.time()-t0,1),seed=seed)

if __name__=='__main__':
    res=[]
    for (n,d,G,seed) in [(6,4,30000,8106),(8,3,20000,8108),(9,4,8000,8109),(12,3,3000,8112),(12,4,3000,9112),(15,4,800,9115)]:
        r=mc(n,d,G,seed); print(r,flush=True); res.append(r)
    json.dump(res,open(OUT,'w',encoding='utf-8'))
    print('saved')
