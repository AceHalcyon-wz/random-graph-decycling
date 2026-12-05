# -*- coding: utf-8 -*-
"""R1564-B: 边界 m=2n-4 的转移二部图 (F2 -> SI) 完美匹配检验。"""
import itertools, random

def forest(n,edges):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in edges:
        a,b=f(u),f(v)
        if a==b: return False
        par[a]=b
    return True

def label(n,edges):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in edges:
        a,b=f(u),f(v)
        if a!=b: par[a]=b
    return tuple(f(i) for i in range(n))

def t_of(l,a,b,g):
    if l[g]==l[a]==l[b]: return 'I'
    if l[g]==l[a] and l[b]!=l[g]: return 'T1'
    if l[g]==l[b] and l[a]!=l[g]: return 'T2'
    if l[a]==l[b] and l[g]!=l[a]: return 'P'
    return 'S'

def kids(n,E,Am):
    """F2 着色把 A 中一条边 e 移到 B 得 SI 着色（mask 列表）。"""
    out=[]; m=len(E)
    for i in range(m):
        if not Am[i]: continue
        A2=[E[j] for j in range(m) if Am[j] and j!=i]
        B2=[E[j] for j in range(m) if (not Am[j]) or j==i]
        if not forest(n,B2): continue
        l2=label(n,A2)
        if l2[0]==l2[1] or l2[0]==l2[2] or l2[1]==l2[2]: continue
        mask=list(Am); mask[i]=False
        out.append(mask)
    return out

def match(adj, nL, nR):
    pairR=[-1]*nR
    def dfs(u,seen):
        for v in adj[u]:
            if seen[v]: continue
            seen[v]=True
            if pairR[v]==-1 or dfs(pairR[v],seen):
                pairR[v]=u; return True
        return False
    res=0
    for u in range(nL):
        if dfs(u,[False]*nR): res+=1
    return res

rng=random.Random(90210)
fails=0; tested=0
for n in (5,6,7):
    m=2*n-4; trials=10 if n<=6 else 6
    for tr in range(trials):
        allE=[(i,j) for i in range(n) for j in range(i+1,n) if not (i<3 and j<3)]
        rng.shuffle(allE); E=allE[:m]
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if any(deg[t]==0 for t in (0,1,2)): continue
        SI=[]; F2=[]
        for mask in itertools.product([0,1],repeat=m):
            Am=[bool(x) for x in mask]; k=sum(Am)
            Aed=[E[j] for j in range(m) if Am[j]]; Bed=[E[j] for j in range(m) if not Am[j]]
            if not (forest(n,Aed) and forest(n,Bed)): continue
            ta,tb=t_of(label(n,Aed),1,2,0),t_of(label(n,Bed),1,2,0)
            if k==n-3 and (ta,tb)==('S','I'): SI.append(tuple(mask))
            elif k==n-2 and (ta,tb) in (('P','T1'),('P','T2'),('T1','T2')): F2.append((tuple(mask),ta,tb))
        if not SI or not F2: continue
        idx={s:i for i,s in enumerate(SI)}
        adj=[]
        for (mask,ta,tb) in F2:
            vs=set()
            for kd in kids(n,E,list(mask)):
                j=idx.get(tuple(kd))
                if j is not None: vs.add(j)
            adj.append(sorted(vs))
        mm=match(adj,len(F2),len(SI))
        tested+=1
        if mm!=len(F2) or len(F2)!=len(SI):
            fails+=1
            print("FAIL n=%d tr=%d F2=%d SI=%d match=%d mindeg=%d"%(n,tr,len(F2),len(SI),mm,min(len(a) for a in adj)))
print("tested=%d fails=%d"%(tested,fails))

