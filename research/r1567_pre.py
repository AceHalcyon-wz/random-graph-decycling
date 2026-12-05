# -*- coding: utf-8 -*-
"""R1567 前置：把边界图 m=2n-4 的 bi-forest 计数与 Delta 的系数逐层对齐。"""
import sys
sys.path.insert(0,'research'); sys.setrecursionlimit(200000)
from r1565a_recur import vec_of, PARTS, idx, addp, D1, D2, S5
def pmul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: out[i+j]+=x*y
    return out
def NM(n,E):
    v=vec_of(n,E)
    def ss(ps):
        r=[0]
        for p in ps: r=addp(r,list(v[idx[p]]))
        return r
    Z=ss(PARTS); X1=ss([p for p in PARTS if p[0]!=p[1]]); X2=ss([p for p in PARTS if p[2]!=p[3]])
    BAD=ss(list(S5)); d1=list(v[idx[D1]]); d2=list(v[idx[D2]]); Xp=addp(d1,d2,-1)
    N=addp(pmul(X1,X2),pmul(Z,BAD),-1)
    return Z,N,dict((p,list(v[idx[p]])) for p in PARTS)
def bothforest_types(n,E):
    m=len(E); full=(1<<m)-1
    def forest(mask):
        par=list(range(n))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for i,(u,v) in enumerate(E):
            if mask>>i&1:
                a,b=f(u),f(v)
                if a==b: return False
                par[a]=b
        return True
    def typ(mask):
        par=list(range(n))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for i,(u,v) in enumerate(E):
            if mask>>i&1:
                a,b=f(u),f(v)
                if a!=b: par[a]=b
        p=[f(i) for i in range(n)]
        # terminals 0,1,2
        if p[0]==p[1]==p[2]: return 'I'
        if p[0]==p[1]: return 'T1'
        if p[0]==p[2]: return 'T2'
        if p[1]==p[2]: return 'P'
        return 'S'
    from collections import Counter
    cnt=Counter(); lay=Counter()
    for A in range(full+1):
        if not forest(A): continue
        B=full^A
        if not forest(B): continue
        ta,tb=typ(A),typ(B)
        cnt[(ta,tb)]+=1; lay[(len([i for i in range(m) if A>>i&1]),(ta,tb))]+=1
    return cnt,lay
n=5
E=[(0,3),(1,3),(2,4),(0,4),(1,4),(3,4)]
E=[tuple(sorted(e)) for e in E]
Z,N,parts=NM(n,E)
print("Delta coeffs:",N)
print("Z:",Z)
cnt,lay=bothforest_types(n,E)
tot=0
for k,v in sorted(cnt.items()): print(k,v)
print("layers:",sorted(lay.items())[:20])
SI=cnt[('S','I')]+cnt[('I','S')]
neg=cnt[('P','T1')]+cnt[('P','T2')]+cnt[('T1','T2')]+cnt[('T1','P')]+cnt[('T2','P')]+cnt[('T2','T1')]
print("SI_total",SI,"NEG_total",neg,"diff",SI-neg)

