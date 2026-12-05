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
def analyze(n,edges,terms):
    m=len(edges); full=(1<<m)-1
    L=[];R=[]
    for mask in range(1<<m):
        okA,labA,cA=comps(n,edges,mask)
        if not okA: continue
        comp=full^mask
        okB,labB,cB=comps(n,edges,comp)
        if not okB: continue
        if cA+cB!=4: continue
        pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
        bA=len(set(pa)); bB=len(set(pb))
        if bA==1 and bB==3 and cA==1 and cB==3: L.append(mask)
        elif bA==2 and bB==2 and blocks(pa)!=blocks(pb): R.append(mask)
    return L,R

def tree_path(edges,mask,n,u,v):
    adj={}
    for k,(a,b) in enumerate(edges):
        if mask>>k&1:
            adj.setdefault(a,[]).append((b,k)); adj.setdefault(b,[]).append((a,k))
    par={u:(None,None)}; st=[u]
    while st:
        cur=st.pop()
        for w,k in adj.get(cur,[]):
            if w not in par: par[w]=(cur,k); st.append(w)
    if v not in par: return None
    out=[]; cur=v
    while par[cur][0] is not None:
        p,k=par[cur]; out.append(k); cur=p
    return out

def lawcheck(n,E,terms):
    m=len(E); full=(1<<m)-1
    L,R=analyze(n,E,terms)
    print("n=%d m=%d |L|=%d |R|=%d  Delta=L-R/2 = %s"%(n,m,len(L),len(R),len(L)-len(R)/2))
    # down degree for each L
    for mask in L:
        okA,labA,cA=comps(n,E,mask); okB,labB,cB=comps(n,E,full^mask)
        labels=set(labB)
        tc={}
        for t in terms: tc.setdefault(labB[t],[]).append(t)
        crit=[]
        for k,(a,b) in enumerate(E):
            if not (mask>>k&1): continue
            if labB[a]==labB[b]: continue
            # Steiner check: A-e, do terminals span?  need T_A
            p=tree_path(E,mask,n,terms[0],terms[1])
            # simpler: check e in Steiner subtree: A-e splits; count terminals each side
            d=DSU(n)
            for kk,(x,y) in enumerate(E):
                if mask>>kk&1 and kk!=k: d.u(x,y)
            g=set(d.f(t) for t in terms)
            if len(g)<3: continue
            # lonely terminal
            side={}
            for t in terms: side.setdefault(d.f(t),[]).append(t)
            t_e=None
            for grp in side.values():
                if len(grp)==1: t_e=grp[0]
            # untouched B comp
            kk=None
            for root,ts in tc.items():
                if all(labB[z]!=root for z in (a,b)): kk=ts[0]
            ok = (kk!=t_e)
            crit.append((E[k],t_e,kk,ok))
        print("  A=%s  downcands=%s  outdeg=%d"%(sorted(E[k] for k in range(m) if mask>>k&1),[c for c in crit],sum(1 for c in crit if c[3])))
    for mask in R:
        okA,labA,cA=comps(n,E,mask); okB,labB,cB=comps(n,E,full^mask)
        # find B comp with 2 terminals
        cnt={}
        for t in terms: cnt.setdefault(labB[t],[]).append(t)
        pair=None
        for r,ts in cnt.items():
            if len(ts)==2: pair=ts
        path=tree_path(E,full^mask,n,pair[0],pair[1])
        cross=[E[k] for k in path if labA[E[k][0]]!=labA[E[k][1]]]
        print("  [R] A=%s Bcomp=%s pair=%s Bpath=%s cross=%s indeg=%d"%(sorted(E[k] for k in range(m) if mask>>k&1), [sorted([v for v in range(n) if labB[v]==r]) for r in cnt], pair, [E[k] for k in path], cross, len(cross)))

n=7
E=[(3,4),(0,4),(3,5),(1,5),(3,6),(2,6),(0,3),(1,6),(2,4),(4,5)]
lawcheck(n,E,(0,1,2))
