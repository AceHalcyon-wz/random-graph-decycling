# -*- coding: utf-8 -*-
"""R1563-C: Δ-核族结构普查（m=2n-4, 无终端-终端边, 连通, 非终端度>=3）。"""
import sys, itertools
sys.path.insert(0,'research')
from r1563a_dpath import Delta
G,A,B=0,1,2
def enumerate_core(n):
    nonterm=list(range(3,n)); T=[0,1,2]
    allowed=[(u,v) for u in nonterm for v in nonterm if u<v]+[(t,z) for t in T for z in nonterm]
    m=2*n-4
    out=[]
    if len(allowed)<m: return out
    for comb in itertools.combinations(range(len(allowed)), m):
        E=[allowed[i] for i in comb]
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if any(deg[z]<3 for z in nonterm): continue
        if any(deg[t]==0 for t in T): continue
        # connectivity
        par=list(range(n))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for (u,v) in E:
            a,b=f(u),f(v)
            if a!=b: par[a]=b
        if len({f(i) for i in range(n)})!=1: continue
        out.append(E)
    return out
tot={}
for n in (5,6,7):
    cs=enumerate_core(n)
    data=[]
    for E in cs:
        d=Delta(n,E,0,1,2)
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        data.append((d,tuple(deg)))
    nonzero=[x for x in data if x[0]!=0]
    tot[n]=(len(cs),len(nonzero),sorted({x[1] for x in data})[:4] if data else [])
    print("n=%d core graphs=%d nonzeroDelta=%d sample degseq=%s"%(n,len(cs),len(nonzero),sorted({x[1] for x in data})[:3]))
print("SUMMARY",{k:(v[0],v[1]) for k,v in tot.items()})

