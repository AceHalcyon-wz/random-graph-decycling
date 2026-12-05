# -*- coding: utf-8 -*-
import random, collections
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
def pathcross(n,edges,sel,lab_other,u,v):
    # path in sel between u,v ; count edges whose endpoints have different lab_other
    adj={}
    for k,(a,b) in enumerate(edges):
        if sel>>k&1:
            adj.setdefault(a,[]).append((b,k)); adj.setdefault(b,[]).append((a,k))
    par={u:(None,None)}; st=[u]
    while st:
        cur=st.pop()
        for w,k in adj.get(cur,[]):
            if w not in par:
                par[w]=(cur,k); st.append(w)
    if v not in par: return None
    cnt=0; cur=v; path=[]
    while par[cur][0] is not None:
        p,k=par[cur]; path.append((p,cur,k)); cnt+= (lab_other[p]!=lab_other[cur]); cur=p
    return cnt,path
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

rng=random.Random(555)
maxA=collections.Counter(); maxB=collections.Counter()
tot=0
for trial in range(40):
    n=rng.choice([6,7,8]); m=2*n-4
    E=rand_graph(rng,n,m)
    full=(1<<m)-1
    for mask in range(1<<m):
        okA,labA,cA=comps(n,E,mask)
        if not okA: continue
        comp=full^mask
        okB,labB,cB=comps(n,E,comp)
        if not okB: continue
        if cA+cB!=4: continue
        tot+=1
        # pairs inside same A comp: A-path crossings of B cut
        bestA=0; bestB=0
        for u in range(n):
            for v in range(u+1,n):
                if labA[u]==labA[v]:
                    r=pathcross(n,E,mask,labB,u,v)
                    if r: bestA=max(bestA,r[0])
                if labB[u]==labB[v]:
                    r=pathcross(n,E,comp,labA,u,v)
                    if r: bestB=max(bestB,r[0])
        maxA[bestA]+=1; maxB[bestB]+=1
print("tight colorings",tot)
print("max crossings on A-path between same-A-comp vertices:",sorted(maxA.items()))
print("max crossings on B-path between same-B-comp vertices:",sorted(maxB.items()))
