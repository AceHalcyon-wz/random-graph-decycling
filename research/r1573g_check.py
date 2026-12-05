# -*- coding: utf-8 -*-
class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x: s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b; return True
        return False
def comps(n,edges,sel):
    d=DSU(n); ok=True
    for k,(x,y) in enumerate(edges):
        if sel>>k&1:
            if not d.u(x,y): ok=False
    roots={}; lab=[]
    for v in range(n):
        r=d.f(v)
        if r not in roots: roots[r]=len(roots)
        lab.append(roots[r])
    return ok,lab,len(roots)
def blocks(p):
    d={}
    for i,x in enumerate(p): d.setdefault(x,[]).append(i)
    return frozenset(frozenset(v) for v in d.values())
n=6
E=[(0,1),(1,2),(2,3),(3,4),(4,5),(0,3),(1,4),(2,5)]
terms=(0,2,4)
m=len(E); full=(1<<m)-1
for mask in range(1<<m):
    okA,labA,cA=comps(n,E,mask)
    if not okA: continue
    comp=full^mask
    okB,labB,cB=comps(n,E,comp)
    if not okB: continue
    if cA+cB!=4: continue
    pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
    if len(set(pa))==1 and len(set(pb))==3 and cA==1 and cB==3:
        lst=[]
        for e,(x,y) in enumerate(E):
            if not (mask>>e&1): continue
            if labB[x]==labB[y]: continue
            A2=mask^(1<<e); B2=comp|(1<<e)
            okA2,lA2,cA2=comps(n,E,A2); okB2,lB2,cB2=comps(n,E,B2)
            if not(okA2 and okB2): continue
            qa=tuple(lA2[t] for t in terms); qb=tuple(lB2[t] for t in terms)
            good = len(set(qa))==2 and len(set(qb))==2 and blocks(qa)!=blocks(qb) and cA2==2 and cB2==2
            lst.append((e,E[e],good,dict(zip(terms,[labB[t] for t in terms]))))
        print("A=",[E[i] for i in range(m) if mask>>i&1],"B=",[E[i] for i in range(m) if comp>>i&1],"outdeg=",sum(1 for z in lst if z[2]))
        for z in lst: print("   ",z)
