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
def bpath(n,edges,sel,x,y):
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
        out.append((par[cur][0],cur,par[cur][1])); cur=par[cur][0]
    return list(reversed(out))
n=6
E=[(0,1),(1,2),(2,3),(3,4),(4,5),(0,3),(1,4),(2,5)]
terms=(0,2,4)
m=len(E); full=(1<<m)-1
cnt=0
for mask in range(1<<m):
    okA,labA,cA=comps(n,E,mask)
    if not okA: continue
    comp=full^mask
    okB,labB,cB=comps(n,E,comp)
    if not okB: continue
    if cA+cB!=4: continue
    pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
    if len(set(pa))==2 and len(set(pb))==2 and blocks(pa)!=blocks(pb) and cA==2 and cB==2:
        cnt+=1
        # find same-B-comp pair
        d={}
        for t in terms: d.setdefault(pb[terms.index(t)],[]).append(t)
        pair=[v for v in d.values() if len(v)==2][0]
        p_,q_=pair
        path=bpath(n,E,comp,p_,q_)
        cross=[(u,v,k,E[k]) for (u,v,k) in path if labA[u]!=labA[v]]
        def setof(sel):
            return sorted(set(edges for i,edges in enumerate(E) if sel>>i&1))
        print("R%d Acomps=%s Bcomps=%s pair=%s Bpath=%s crossing=%s"%(cnt, [sorted([v for v in range(n) if labA[v]==r]) for r in set(labA)],
              [sorted([v for v in range(n) if labB[v]==r]) for r in set(labB)], pair, [(u,v) for (u,v,k) in path], cross))
        if cnt>=6: break
