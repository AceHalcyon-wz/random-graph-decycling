# -*- coding: utf-8 -*-
import random
from collections import Counter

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

def path_edges(n,edges,sel,x,y):
    # edges of the unique path in forest sel between x,y
    adj={}
    for k,(u,v) in enumerate(edges):
        if sel>>k&1:
            adj.setdefault(u,[]).append((v,k)); adj.setdefault(v,[]).append((u,k))
    par={x:(None,None)}; st=[x]
    while st:
        cur=st.pop()
        for w,k in adj.get(cur,[]):
            if w not in par:
                par[w]=(cur,k); st.append(w)
    if y not in par: return None
    out=[]; cur=y
    while par[cur][0] is not None:
        out.append(par[cur][1]); cur=par[cur][0]
    return out

def degree_stats(n,edges,terms):
    m=len(edges); full=(1<<m)-1
    outdeg=[]; indeg=[]
    for mask in range(1<<m):
        okA,labA,cA=comps(n,edges,mask)
        if not okA: continue
        comp=full^mask
        okB,labB,cB=comps(n,edges,comp)
        if not okB: continue
        if cA+cB!=4: continue
        pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
        bA=len(set(pa)); bB=len(set(pb))
        if bA==1 and bB==3 and cA==1 and cB==3:
            # L: count valid A->B moves
            cnt=0
            for e,(x,y) in enumerate(edges):
                if not (mask>>e&1): continue
                if labB[x]==labB[y]: continue
                A2 = mask ^ (1<<e); B2 = comp | (1<<e)
                okA2,lA2,cA2=comps(n,edges,A2)
                okB2,lB2,cB2=comps(n,edges,B2)
                if not(okA2 and okB2): continue
                qa=tuple(lA2[t] for t in terms); qb=tuple(lB2[t] for t in terms)
                if len(set(qa))==2 and len(set(qb))==2 and blocks(qa)!=blocks(qb) and cA2==2 and cB2==2:
                    cnt+=1
            outdeg.append(cnt)
        elif bA==2 and bB==2 and blocks(pa)!=blocks(pb) and cA==2 and cB==2:
            cnt=0
            for e,(x,y) in enumerate(edges):
                if not (comp>>e&1): continue
                if labA[x]==labA[y]: continue
                A2 = mask | (1<<e); B2 = comp ^ (1<<e)
                okA2,lA2,cA2=comps(n,edges,A2)
                okB2,lB2,cB2=comps(n,edges,B2)
                if not(okA2 and okB2): continue
                qa=tuple(lA2[t] for t in terms); qb=tuple(lB2[t] for t in terms)
                if len(set(qb))==3 and len(set(qa))==1 and cA2==1 and cB2==3:
                    cnt+=1
            indeg.append(cnt)
    return outdeg,indeg

def rand_graph(rng,n,m):
    edges=set()
    for v in range(1,n):
        u=rng.randrange(v); edges.add((min(u,v),max(u,v)))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    for e in allp:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)

rng=random.Random(20261030)
tot_out=Counter(); tot_in=Counter(); bad=0; ngraph=0
for trial in range(40):
    n=rng.choice([5,6,7]); m=2*n-4
    E=rand_graph(rng,n,m)
    terms=(0,1,2)
    o,i=degree_stats(n,E,terms)
    if not o: continue
    ngraph+=1
    tot_out.update(o); tot_in.update(i)
    if any(c!=2 for c in o) or any(c!=1 for c in i):
        bad+=1
        print("VIOL n=%d m=%d E=%s out=%s in=%s"%(n,m,E,o,i))
print("graphs",ngraph,"bad",bad)
print("outdeg dist",sorted(tot_out.items()))
print("indeg dist",sorted(tot_in.items()))
