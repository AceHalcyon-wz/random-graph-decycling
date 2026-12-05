# -*- coding: utf-8 -*-
# r2041_simple_exact.py : 简单 d-正则图的完全枚举 -> pf/raw 一二阶矩精确值
import sys,time,json
from math import comb,factorial
sys.stdout.reconfigure(encoding='utf-8')
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r2041_simple_exact.json'

def gen_regular(n,d,limit=None):
    # 生成全部标号 d-正则简单图（邻接位掩码列表），DFS 按顶点分配邻居
    adj=[0]*n; deg=[0]*n
    res=[]
    def feasible(u):
        # 剩余顶点 u..n-1 的容量之和必须能填满需求
        need=0; cap=0
        for v in range(u,n):
            r=d-deg[v]
            if r<0: return False
            need+=r; cap+=r
        return True
    def rec(u):
        if limit is not None and len(res)>=limit: return
        if u==n:
            res.append(tuple(adj)); return
        need=d-deg[u]
        cand=[v for v in range(u+1,n) if deg[v]<d]
        if need>len(cand): return
        import itertools
        for ch in itertools.combinations(cand,need):
            m=0
            for v in ch: m|=1<<v
            ok=True
            for v in ch:
                deg[v]+=1
                if deg[v]>d: ok=False
            if ok:
                adj[u]=m
                for v in ch: adj[v]|=1<<u
                rec(u+1)
                for v in ch: adj[v]&=~(1<<u)
                adj[u]=0
            for v in ch: deg[v]-=1
            if limit is not None and len(res)>=limit: return
    rec(0)
    return res

def moments(n,d,graphs,k):
    masks=[]
    # 预处理：每个 k-子集内部的边数（用位运算按图算，遍历图）
    Xs=[]; Xr=[]
    for adj in graphs:
        xpf=0; xraw=0
        subs=list(itertools.combinations(range(n),k))
        for A in subs:
            m=0
            for v in A: m|=1<<v
            # 边数
            e=0
            for v in A:
                e+=(adj[v]&m).bit_count()
            e//=2
            if e==k: xraw+=1
            # 分量 e=v 判定
            par={v:v for v in A}
            def find(a):
                while par[a]!=a: par[a]=par[par[a]]; a=par[a]
                return a
            for v in A:
                nb=adj[v]&m
                for w in A:
                    if nb>>w & 1:
                        ra=find(v); rb=find(w)
                        if ra!=rb: par[rb]=ra
            comp={}
            for v in A: comp.setdefault(find(v),[0,0])
            for v in A: comp[find(v)][0]+=1
            for v in A:
                nb=adj[v]&m
                cnt=nb.bit_count()
                comp[find(v)][1]+=cnt
            ok=True
            for c,(vv,ee2) in comp.items():
                if ee2//2!=vv: ok=False; break
            if ok: xpf+=1
        Xs.append(xpf); Xr.append(xraw)
    return Xs,Xr

if __name__=='__main__':
    import itertools
    recs=[]
    for (n,d) in [(4,3),(6,4),(8,4),(8,3),(9,4)]:
        k=n*d//(2*d-2)
        t0=time.time()
        if n*d//(2*d-2)!=n*d/(2*d-2):
            print('skip (k non-integer) n=%d d=%d'%(n,d),flush=True); continue
        gs=gen_regular(n,d)
        tgen=time.time()-t0
        Xs,Xr=moments(n,d,gs,k)
        G=len(gs); EX=sum(Xs)/G; EX2=sum(x*x for x in Xs)/G
        EXr=sum(Xr)/G; EXr2=sum(x*x for x in Xr)/G
        rec=dict(n=n,d=d,k=k,G=G,EX=EX,EX2=EX2,ratio=EX2/(EX*EX) if EX else None,
                 EXraw=EXr,ratio_raw=EXr2/(EXr*EXr) if EXr else None,tgen=round(tgen,2),secs=round(time.time()-t0,1))
        print(rec,flush=True); recs.append(rec)
        json.dump(recs,open(OUT,'w',encoding='utf-8'))
