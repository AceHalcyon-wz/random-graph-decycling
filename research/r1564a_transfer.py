# -*- coding: utf-8 -*-
"""R1564-A: 边界层间换边转移计数（自带森林/标号工具）。"""
import itertools, random

def forest(n, edges):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in edges:
        a,b=f(u),f(v)
        if a==b: return False
        par[a]=b
    return True

def label(n, edges):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in edges:
        a,b=f(u),f(v)
        if a!=b: par[a]=b
    return [f(i) for i in range(n)]

def t_of(l,a,b,g):
    if l[g]==l[a]==l[b]: return 'I'
    if l[g]==l[a] and l[b]!=l[g]: return 'T1'
    if l[g]==l[b] and l[a]!=l[g]: return 'T2'
    if l[a]==l[b] and l[g]!=l[a]: return 'P'
    return 'S'

def adm_lower(n,E,Am,ga=0,aa=1,ba=2):
    out=[]; m=len(E)
    for i in range(m):
        if not Am[i]: continue
        A2=[E[j] for j in range(m) if Am[j] and j!=i]
        B2=[E[j] for j in range(m) if (not Am[j]) or j==i]
        if not forest(n,B2): continue
        l2=label(n,A2)
        if l2[ga]==l2[aa] or l2[ga]==l2[ba] or l2[aa]==l2[ba]: continue
        out.append(i)
    return out

def adm_upper(n,E,Am,ga=0,aa=1,ba=2):
    out=[]; m=len(E)
    for i in range(m):
        if Am[i]: continue
        A2=[E[j] for j in range(m) if Am[j] or j==i]
        B2=[E[j] for j in range(m) if (not Am[j]) and j!=i]
        if not (forest(n,A2) and forest(n,B2)): continue
        out.append((i,t_of(label(n,A2),aa,ba,ga),t_of(label(n,B2),aa,ba,ga)))
    return out

rng=random.Random(4242)
for n in (5,6,7):
    m=2*n-4; trials=10 if n==5 else (6 if n==6 else 4); ok=0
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
            if k==n-3 and (ta,tb)==('S','I'): SI.append(Am)
            elif k==n-2 and (ta,tb) in (('P','T1'),('P','T2'),('T1','T2')): F2.append((Am,ta,tb))
        if not SI or not F2: continue
        ok+=1; lo={}
        for (Am,ta,tb) in F2:
            c=adm_lower(n,E,Am); lo[(ta,tb)]=lo.get((ta,tb),[])+[len(c)]
        up={}
        for Am in SI:
            c=adm_upper(n,E,Am); up[len(c)]=up.get(len(c),0)+1
        print("n=%d tr=%d SI=%d F2=%d lower(min,max,sum)#=%s upper=%s"%(
            n,tr,len(SI),len(F2),
            {k:(min(v),max(v),sum(v),len(v)) for k,v in sorted(lo.items())}, dict(sorted(up.items()))))
    print("n=%d usable=%d"%(n,ok))

