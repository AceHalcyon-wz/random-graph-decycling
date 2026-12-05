# -*- coding: utf-8 -*-
import sys, os, json, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding='utf-8')
import r1531a_Rrec as rr

def paddv(ps):
    r=[]
    for p in ps: r=rr.padd(r,p)
    return r

def pieces(n,E):
    Z=rr.partition_polys(n,E,(0,1,2,3)); keys=list(Z.keys())
    def same(p,i,j): return p[i]==p[j]
    def sel(f): return [Z[k] for k in keys if f(k)]
    ALL=paddv(sel(lambda p: same(p,0,1) and same(p,2,3)))
    A=paddv(sel(lambda p: (not same(p,0,1)) and (not same(p,2,3))))
    Pv=paddv(sel(lambda p: (not same(p,0,1)) and same(p,2,3)))
    Qv=paddv(sel(lambda p: same(p,0,1) and (not same(p,2,3))))
    d1v=paddv(sel(lambda p: same(p,0,2) and same(p,1,3) and not same(p,0,1)))
    d2v=paddv(sel(lambda p: same(p,0,3) and same(p,1,2) and not same(p,0,1)))
    bad=rr.psub(A, rr.padd(d1v,d2v))
    Zt=paddv([Z[k] for k in keys])
    return dict(Z=Zt,A=A,P=Pv,Q=Qv,d1=d1v,d2=d2v,b=bad,Z4=ALL)

def cls(n,E):
    adj={i:set() for i in range(n)}
    for (u,v) in E: adj[u].add(v); adj[v].add(u)
    # connectivity of terminals
    seen={0}; st=[0]
    while st:
        x=st.pop()
        for y in adj[x]:
            if y not in seen: seen.add(y); st.append(y)
    conn = all(t in seen for t in (0,1,2,3))
    # bridges
    idx={}; low={}; br=set(); cnt=[0]
    sys.setrecursionlimit(10000)
    def dfs(u,pe):
        idx[u]=low[u]=cnt[0]; cnt[0]+=1
        for v in adj[u]:
            e=tuple(sorted((u,v)))
            if e==pe: continue
            if v in idx: low[u]=min(low[u],idx[v])
            else:
                dfs(v,e); low[u]=min(low[u],low[v])
                if low[v]>idx[u]: br.add(e)
    for i in range(n):
        if i not in idx: dfs(i,None)
    art=set()
    for x in range(n):
        # articulation: removing x disconnects terminals from each other
        if x in (0,1,2,3): continue
        comp=[c for c in range(n) if c!=x]
        par={c:c for c in comp}
        def f(a):
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            return a
        for (u,v) in E:
            if u==x or v==x: continue
            par[f(u)]=f(v)
        ts={f(t) for t in (0,1,2,3) if t!=x}
        if len(ts)>1: art.add(x)
    return dict(conn=conn,bridges=len(br),art=len(art),degs={i:len(adj[i]) for i in range(n)})

random.seed(11)
def rand_2conn(n,m):
    for _ in range(60):
        E=set()
        # cycle through all vertices
        perm=list(range(n)); random.shuffle(perm)
        for i in range(n): E.add(tuple(sorted((perm[i],perm[(i+1)%n]))))
        while len(E)<m:
            u,v=random.sample(range(n),2); E.add(tuple(sorted((u,v))))
        E=list(E)
        c=cls(n,E)
        if c['bridges']==0 and c['art']==0 and c['conn'] and all(c['degs'][i]>=2 for i in range(n) if i>3):
            return E
    return None

tests=[]
# structured: K4 core + random
for n in (6,7,8,9):
    for m in (n, n+1, n+2, n+4, 2*n-2):
        for _ in range(12):
            E=rand_2conn(n,min(m,n*(n-1)//2))
            if E: tests.append((n,E))
tests=[(n,E) for (n,E) in tests if len(E)<=13]
res={'hard':0,'pq_ge_az4_fail':0,'R_fail':0,'val_fail':0,'ex':[]}
for (n,E) in tests:
    c=cls(n,E)
    if not (c['conn'] and c['bridges']==0 and c['art']==0 and all(c['degs'][i]>=2 for i in range(n) if i>3)): continue
    pc=pieces(n,E)
    d=rr.psub(rr.pmul(pc['P'],pc['Q']), rr.pmul(pc['A'],pc['Z4']))
    R=rr.N_X_R(n,E)[2]
    res['hard']+=1
    if not rr.nonneg(rr.trim(d)):
        res['pq_ge_az4_fail']+=1
        if len(res['ex'])<5: res['ex'].append({'n':n,'E':E,'diff':rr.trim(d)[:14]})
    if not rr.nonneg(rr.trim(R)): res['R_fail']+=1
    for t in (1,2,5,10):
        def ev(p): return sum(c*t**i for i,c in enumerate(p)) if p else 0
        if ev(rr.trim(d))<0: res['val_fail']+=1; break
print(json.dumps(res,indent=1)[:2500])
