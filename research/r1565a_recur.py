# -*- coding: utf-8 -*-
"""R1565-A: 删-缩递归引擎（利用 R1542-A 向量可加性），把 R 计算推到更大 n。"""
import sys, random, json
sys.setrecursionlimit(100000)

PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
D1=(0,1,0,1); D2=(0,1,1,0)
S5=set([(0,1,0,2),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,3)])
NOTX=[p for p in PARTS if p[0]!=p[1]]
NOTY=[p for p in PARTS if p[2]!=p[3]]
idx={p:i for i,p in enumerate(PARTS)}

def addp(a,b,s=1):
    n=max(len(a),len(b)); out=[0]*n
    for i in range(n):
        x=a[i] if i<len(a) else 0
        y=b[i] if i<len(b) else 0
        out[i]=x+s*y
    while len(out)>1 and out[-1]==0: out.pop()
    return out
def sh(a,k):
    return [0]*k+a
def paddv(x,y,s=1):
    return [addp(x[i],y[i],s) for i in range(15)]

def Zpi_direct(n,E):
    """返回 15 个多项式（对 ≤3 条边的小图）。"""
    out=[[0] for _ in range(15)]
    m=len(E)
    for mask in range(1<<m):
        par=list(range(n))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        ok=True; cnt=0
        for i in range(m):
            if mask>>i & 1:
                u,v=E[i]; a,b=f(u),f(v)
                if a==b: ok=False; break
                par[a]=b; cnt+=1
        if not ok: continue
        pi=tuple(f(0) if False else 0 for _ in range(4))
        lab=[f(i) for i in range(n)]
        # 4-终端限制划分
        mp={}; nxt=0; t4=[]
        for t in range(4):
            if lab[t] not in mp: mp[lab[t]]=nxt; nxt+=1
            t4.append(mp[lab[t]])
        key=tuple(t4)
        j=idx.get(key)
        if j is None: continue
        p=out[j]
        while len(p)<=cnt: p.append(0)
        p[cnt]+=1
    return [tuple(x) for x in out]

def canon(n,E):
    return (n, tuple(sorted(tuple(sorted(e)) for e in E)))
CACHE={}
def vec_of(n,E):
    key=canon(n,E)
    if key in CACHE: return CACHE[key]
    # 找可用边（至多一个终端端点）
    pick=None
    for i,e in enumerate(E):
        u,v=e
        if (u<4)+(v<4)<=1:
            pick=i; break
    if pick is None:
        res=Zpi_direct(n,E)
    else:
        e=E[pick]; rest=E[:pick]+E[pick+1:]
        v1=vec_of(n,rest)
        u,v=e
        # 收缩：删 v，u 保留（若 u>v 交换使保留小者）
        keep,gone=(u,v) if u<v else (v,u)
        mp={}; nxt=0
        for x in range(n):
            if x==gone: continue
            mp[x]=nxt; nxt+=1
        mp[gone]=mp[keep]
        E2=[]
        for (a,b) in rest:
            a2=mp[a]; b2=mp[b]
            if a2!=b2: E2.append((a2,b2) if a2<b2 else (b2,a2))
        v2=vec_of(nxt,E2)
        res=tuple(tuple(addp(list(v1[i]),list(v2[i]),1)) for i in range(15))
        res=[addp(list(v1[i]),sh(list(v2[i]),1)) for i in range(15)]
        res=tuple(tuple(x) for x in res)
    CACHE[key]=res
    return res

def Q_of(v):
    A=[0]; P=[0]; Q=[0]; Z4=[0]; d1=[0]; d2=[0]
    tot=[0]
    for p in PARTS:
        val=v[idx[p]]
        tot=addp(tot,list(val))
    def ssum(ps):
        r=[0]
        for p in ps: r=addp(r,list(v[idx[p]]))
        return r
    P=ssum(NOTX); Qv=ssum(NOTY); A=ssum([p for p in PARTS if p in S5])
    d1=list(v[idx[D1]]); d2=list(v[idx[D2]])
    t1=addp(addp(P,Qv),A)      # NOTX + NOTY + S5 ... 用精确 Q 式：实现见下
    return None

def R_of(n,E):
    v=vec_of(n,E)
    def ssum(ps):
        r=[0]
        for p in ps: r=addp(r,list(v[idx[p]]))
        return r
    Z=ssum(PARTS); P=ssum([p for p in PARTS if p not in ()]) # placeholder
    NOTXp=[p for p in PARTS if p[0]!=p[1]]; NOTYp=[p for p in PARTS if p[2]!=p[3]]
    X1=ssum(NOTXp); X2=ssum(NOTYp); BAD=ssum([p for p in S5])
    d1=list(v[idx[D1]]); d2=list(v[idx[D2]])
    N=addp([ (a if a else 0) for a in [0] ],[0]) 
    # N = X1*X2 - Z*BAD ; X = d1-d2 ; R = N - X^2
    def pmul(a,b):
        out=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y: out[i+j]+=x*y
        return out
    Np=addp(pmul(X1,X2), pmul(Z,BAD), -1)
    Xp=addp(d1,d2,-1)
    Rp=addp(Np, pmul(Xp,Xp), -1)
    return Rp, Xp, Np

if __name__=='__main__':
    import time
    sys.path.insert(0,'research')
    # 校验：与引擎对比
    import r1531a_Rrec as rr
    rng=random.Random(2026)
    fails=0; tested=0
    t0=time.time()
    for n in (5,6,7):
        for tr in range(6):
            allE=[(i,j) for i in range(n) for j in range(i+1,n) if not (i<4 and j<4)]
            rng.shuffle(allE)
            m=min(len(allE), 2*n-4)
            E=allE[:rng.randint(n-1,m)]
            deg=[0]*n
            for (u,v) in E: deg[u]+=1; deg[v]+=1
            if any(deg[t]==0 for t in range(4)): continue
            got,_,_=R_of(n,E)
            ref=rr.N_X_R(n,E)[2]
            tested+=1
            if list(got)!=list(ref):
                fails+=1
                print("MISMATCH n=%d E=%s got=%s ref=%s"%(n,E,got,ref))
    print("validate tested=%d fails=%d time=%.1fs cache=%d"%(tested,fails,time.time()-t0,len(CACHE)))

