# -*- coding: utf-8 -*-
"""R1545-B：一般边权下的 R(w) 与单调性检验（Fraction 精确）。"""
import sys, itertools, random, json
from fractions import Fraction as Fr
sys.stdout.reconfigure(encoding='utf-8')
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
def same(p,i,j): return p[i]==p[j]
D1=(0,1,0,1); D2=(0,1,1,0)
NOTX=set(p for p in PARTS if not same(p,0,1))
NOTY=set(p for p in PARTS if not same(p,2,3))
S5=set(p for p in PARTS if p in NOTX and p in NOTY and p not in (D1,D2))
def canon(par):
    mp={}; nxt=0; out=[]
    for x in par:
        if x not in mp: mp[x]=nxt; nxt+=1
        out.append(mp[x])
    return tuple(out)
def vweighted(n,E,terms,w):
    m=len(E); T=list(terms); v=[Fr(0)]*15; idx={p:i for i,p in enumerate(PARTS)}
    for mask in range(1<<m):
        par=list(range(n)); ok=True; wt=Fr(1); cnt=0
        for j in range(m):
            if mask>>j & 1:
                a,b=E[j]; wt*=w[j]; cnt+=1
                ra,rb=a,b
                while par[ra]!=ra: ra=par[ra]
                while par[rb]!=rb: rb=par[rb]
                if ra==rb: ok=False; break
                par[ra]=rb
        if not ok: continue
        p=canon([par[t] for t in T]); v[idx[p]]+=wt
    return v
def Q(v):
    sx=sum((v[i] for i,p in enumerate(PARTS) if p in NOTX), Fr(0))
    sy=sum((v[i] for i,p in enumerate(PARTS) if p in NOTY), Fr(0))
    sa=sum(v); sb=sum((v[i] for i,p in enumerate(PARTS) if p in S5), Fr(0))
    return sx*sy - sa*sb - (v[PARTS.index(D1)]-v[PARTS.index(D2)])**2
def comps(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E:
        ra,rb=f(a),f(b)
        if ra!=rb: par[ra]=rb
    return [f(i) for i in range(n)]
random.seed(7)
TERMS=(0,1,2,3)
stats={'graphs':0,'Rneg':0,'mono_fail':0,'edges_tested':0}
worst=None
for trial in range(120):
    n=random.choice([5,5,6,6,7])
    Vn=list(itertools.combinations(range(n),2))
    m=random.randint(4,min(9,len(Vn))); E=sorted(random.sample(Vn,m))
    c=comps(n,E)
    if len({c[t] for t in TERMS})>1: continue
    stats['graphs']+=1
    for _ in range(3):
        w=[Fr(random.randint(1,6),random.randint(1,3)) for _ in E]
        R0=Q(vweighted(n,E,TERMS,w))
        if R0<0:
            stats['Rneg']+=1
            if worst is None or R0<worst[0]: worst=(R0,n,E,[str(x) for x in w])
        # 单调性：逐边增大
        for j in range(m):
            for h in (Fr(1),Fr(3,2)):
                w2=list(w); w2[j]+=h
                if Q(vweighted(n,E,TERMS,w2))-R0 < 0:
                    stats['mono_fail']+=1
            stats['edges_tested']+=1
print(json.dumps(stats,ensure_ascii=False))
if worst: print("worst Rneg:",worst[0],"n",worst[1],"E",worst[2],"w",worst[3])
