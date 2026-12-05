# -*- coding: utf-8 -*-
# r2042_simple_exact.py (fixed2) : 完全枚举标号 d-正则简单图 -> pf/raw 精确一/二阶矩
import sys,time,json,itertools
sys.stdout.reconfigure(encoding='utf-8')
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2042_simple_exact.json'

def iter_regular(n,d):
    adj=[0]*n; deg=[0]*n
    def rec(u):
        if u==n:
            yield tuple(adj); return
        need=d-deg[u]
        cand=[v for v in range(u+1,n) if deg[v]<d]
        if need<0 or need>len(cand): return
        for ch in itertools.combinations(cand,need):
            m=0
            for v in ch: m|=1<<v
            prev=adj[u]
            for v in ch: adj[v]|=1<<u; deg[v]+=1
            adj[u]=prev|m
            s=0; ok=True
            for v in range(u+1,n):
                r=d-deg[v]
                if r<0: ok=False; break
                s+=r
            bnd=(n-u-1)*(n-u-2)
            if ok and s%2==0 and s<=bnd:
                yield from rec(u+1)
            adj[u]=prev
            for v in ch: adj[v]&=~(1<<u); deg[v]-=1
    yield from rec(0)

def pf_ok(A,adj):
    la=list(A)
    par={v:v for v in la}
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for v in la:
        nb=adj[v]
        for w in la:
            if nb>>w&1:
                ra=find(v); rb=find(w)
                if ra!=rb: par[rb]=ra
    comp={}
    for v in la: comp.setdefault(find(v),[0,0])
    for v in la: comp[find(v)][0]+=1
    for v in la:
        nb=adj[v]
        c=0
        for w in la: c+=(nb>>w)&1
        comp[find(v)][1]+=c
    return all(ee//2==vv for vv,ee in comp.values())

def run(n,d):
    k=n*d//(2*d-2)
    subs=[(A,sum(1<<v for v in A)) for A in itertools.combinations(range(n),k)]
    G=0; S1=0; S2=0; R1=0; R2=0; t0=time.time()
    for adj in iter_regular(n,d):
        G+=1
        xpf=0; xraw=0
        for (A,m) in subs:
            e=0
            for v in A: e+=(adj[v]&m).bit_count()
            e//=2
            if e==k:
                xraw+=1
                if pf_ok(A,adj): xpf+=1
        S1+=xpf; S2+=xpf*xpf; R1+=xraw; R2+=xraw*xraw
    EX=S1/G; EX2=S2/G; EXr=R1/G; EXr2=R2/G
    return dict(n=n,d=d,k=k,G=G,EX=EX,EX2=EX2,ratio=EX2/(EX*EX) if EX>0 else None,
                EXraw=EXr,ratio_raw=EXr2/(EXr*EXr) if EXr>0 else None,secs=round(time.time()-t0,1))

if __name__=='__main__':
    res=[]
    for (n,d) in [(4,3),(6,4),(8,3),(9,4)]:
        r=run(n,d)
        print(r,flush=True); res.append(r)
        json.dump(res,open(OUT,'w',encoding='utf-8'))
