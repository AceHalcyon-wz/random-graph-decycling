# -*- coding: utf-8 -*-
# R1574-B: single-flip bipartite graph between (S,I) colorings and 3 unordered negative-type colorings
# check perfect matching existence (Hopcroft-Karp) and canonical-rule injectivity
import random
from collections import Counter, defaultdict

class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x:
            s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b; return True
        return False

def lab_of(n,edges,mask):
    d=DSU(n); ok=True
    for k,(x,y) in enumerate(edges):
        if mask>>k&1:
            if not d.u(x,y): ok=False
    roots={}; lab=[]
    for v in range(n):
        r=d.f(v)
        if r not in roots: roots[r]=len(roots)
        lab.append(roots[r])
    return ok,lab,len(roots)

def tp3(p,terms):
    g,a,b=[p[t] for t in terms]
    if g==a==b: return 'I'
    if g==a: return 'T1'
    if g==b: return 'T2'
    if a==b: return 'P'
    return 'S'

def connected(n,edges):
    d=DSU(n)
    for (x,y) in edges: d.u(x,y)
    return all(d.f(v)==d.f(0) for v in range(n))

def build(n,edges,terms):
    m=len(edges); full=(1<<m)-1
    idx={}
    for mask in range(1<<m):
        okA,labA,cA=lab_of(n,edges,mask)
        if not okA: continue
        okB,labB,cB=lab_of(n,edges,full^mask)
        if not okB: continue
        if cA+cB!=4: continue
        ta=tp3(labA,terms); tb=tp3(labB,terms)
        idx[mask]=(full^mask,ta,tb,cA,cB)
    L=[k for k,v in idx.items() if (v[1],v[2])==('S','I')]
    R=[k for k,v in idx.items() if (v[1],v[2]) in (('P','T1'),('P','T2'),('T1','T2'))]
    return idx,L,R

def neigh(idx,L,R,m):
    Rset=set(R); Lset=set(L)
    down=defaultdict(list)   # L -> [R]
    up=defaultdict(list)     # R -> [L]
    for a in L:
        for e in range(m):
            if not (a>>e&1):     # e in B, move to A
                na=a|(1<<e)
                if na in Rset: down[a].append(e)
    for b in R:
        for e in range(m):
            if b>>e&1:           # e in A, move to B
                nb=b^(1<<e)
                if nb in Lset: up[b].append(e)
    return down,up

def hopcroft_karp(adj, nl, nr):
    INF=float('inf')
    pairU=[-1]*nl; pairV=[-1]*nr; dist=[0]*nl
    def bfs():
        q=[]
        for u in range(nl):
            if pairU[u]==-1: dist[u]=0; q.append(u)
            else: dist[u]=INF
        found=False
        while q:
            u=q.pop(0)
            for v in adj[u]:
                w=pairV[v]
                if w==-1: found=True
                elif dist[w]==INF:
                    dist[w]=dist[u]+1; q.append(w)
        return found
    def dfs(u):
        for v in adj[u]:
            w=pairV[v]
            if w==-1 or (dist[w]==dist[u]+1 and dfs(w)):
                pairU[u]=v; pairV[v]=u; return True
        dist[u]=INF
        return False
    res=0
    while bfs():
        for u in range(nl):
            if pairU[u]==-1 and dfs(u): res+=1
    return res, pairU

def analyze(n,edges,terms,verbose=True):
    m=len(edges)
    idx,L,R=build(n,edges,terms)
    if not L and not R:
        if verbose: print("n=%d m=%d  L=R=0 (trivial)"%(n,m))
        return None
    down,up=neigh(idx,L,R,m)
    Ls=sorted(L); Rs=sorted(R)
    li={a:i for i,a in enumerate(Ls)}; ri={b:i for i,b in enumerate(Rs)}
    adjd=[[ri[b] for b in []] for _ in Ls]
    # build adjacency: L -> R via flip e (edge index) reaching R
    adjd=[[] for _ in Ls]
    for a in Ls:
        for e in down.get(a,[]):
            b=a|(1<<e)
            adjd[li[a]].append(ri[b])
    adju=[[] for _ in Rs]
    for b in Rs:
        for e in up.get(b,[]):
            a=b^(1<<e)
            adju[ri[b]].append(li[a])
    pmd,_=hopcroft_karp(adjd,len(Ls),len(Rs))
    pmu,_=hopcroft_karp(adju,len(Rs),len(Ls))
    # canonical rules injectivity: min edge index
    def rule_inj(pairs, key):
        seen={}
        coll=0
        for src,e,tgt in pairs:
            if tgt in seen: coll+=1
            else: seen[tgt]=src
        return coll, len(seen)
    pairs_down=[(a,e,a|(1<<e)) for a in Ls for e in down.get(a,[])]
    pairs_up=[(b,e,b^(1<<e)) for b in Rs for e in up.get(b,[])]
    best_d=None
    for label,f in [("min",min),("max",max)]:
        chosen={}
        for a in Ls:
            cand=down.get(a,[])
            if cand: chosen[a]=f(cand)
        inv=defaultdict(list)
        for a,e in chosen.items(): inv[a|(1<<e)].append(a)
        coll=sum(1 for v in inv.values() if len(v)>1)
        cov=len(inv)
        if verbose: print("   L->R rule %s edge: images=%d/%d distinct, collisions=%d, missing L=%d"%(label,cov,len(Ls),coll,len(Ls)-len(chosen)))
    for label,f in [("min",min),("max",max)]:
        chosen={}
        for b in Rs:
            cand=up.get(b,[])
            if cand: chosen[b]=f(cand)
        inv=defaultdict(list)
        for b,e in chosen.items(): inv[b^(1<<e)].append(b)
        coll=sum(1 for v in inv.values() if len(v)>1)
        cov=len(inv)
        if verbose: print("   R->L rule %s edge: images=%d/%d distinct, collisions=%d, missing R=%d"%(label,cov,len(Rs),coll,len(Rs)-len(chosen)))
    if verbose:
        ddist=Counter(len(down.get(a,[])) for a in Ls)
        udist=Counter(len(up.get(b,[])) for b in Rs)
        print("n=%d m=%d |L|=%d |R|=%d  PM(L->R)=%d/%d PM(R->L)=%d/%d  outdeg=%s indeg=%s"%(
            n,m,len(Ls),len(Rs),pmd,len(Ls),pmu,len(Rs),dict(sorted(ddist.items())),dict(sorted(udist.items()))))
    return len(Ls),len(Rs),pmd,pmu

tests=[(7,[(3,4),(0,4),(3,5),(1,5),(3,6),(2,6),(0,3),(1,6),(2,4),(4,5)]),
       (6,[(0,1),(0,2),(0,3),(0,4),(0,5),(2,3),(2,4),(2,5)]),
       (6,[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5),(2,5),(0,4)]),
       (5,[(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]),
       (7,[(0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(0,3),(1,4),(2,5),(0,6)])]
random.seed(99)
cnt=0
while cnt<14:
    n=random.choice([5,6,7])
    m=2*n-4
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allp); E=allp[:m]
    if not connected(n,E): continue
    tests.append((n,E)); cnt+=1

for t in tests:
    try:
        analyze(t[0],t[1],(0,1,2))
    except Exception as ex:
        print("ERR",t[0],repr(ex))
