# -*- coding: utf-8 -*-
import collections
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
def enumerateLR(n,E,terms):
    m=len(E); full=(1<<m)-1
    L=[];R=[]
    for mask in range(1<<m):
        okA,labA,cA=comps(n,E,mask)
        if not okA: continue
        comp=full^mask
        okB,labB,cB=comps(n,E,comp)
        if not okB: continue
        if cA+cB!=4: continue
        pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
        bA=len(set(pa)); bB=len(set(pb))
        if bA==1 and bB==3 and cA==1 and cB==3: L.append((mask,comp,labA,labB))
        elif bA==2 and bB==2 and blocks(pa)!=blocks(pb): R.append((mask,comp,labA,labB))
    return L,R
def outdeg(n,E,terms,mask,labB):
    m=len(E); res=[]
    for k,(a,b) in enumerate(E):
        if not (mask>>k&1): continue
        if labB[a]==labB[b]: continue
        d=DSU(n)
        for kk,(x,y) in enumerate(E):
            if (mask>>kk&1) and kk!=k: d.u(x,y)
        g=set(d.f(t) for t in terms)
        if len(g)<2: continue   # e not on Steiner subtree
        # lonely terminal
        side={}
        for t in terms: side.setdefault(d.f(t),[]).append(t)
        tel=[grp[0] for grp in side.values() if len(grp)==1]
        if len(tel)!=1: continue
        t_e=tel[0]
        # untouched B comp terminal
        kk_=None
        for root in set(labB):
            ts=[t for t in terms if labB[t]==root]
            if ts and all(labB[a2]!=root and labB[b2]!=root for a2,b2 in [E[k]]):
                kk_=ts[0]
        ok = (kk_!=t_e)
        res.append((E[k],t_e,kk_,ok))
    return res
def indeg(n,E,terms,mask,comp,labA,labB):
    # e in B=comp ; e crosses A comps ; on B path between the two terminals in same B comp
    cnt={}
    for t in terms: cnt.setdefault(labB[t],[]).append(t)
    pair=None
    for r,ts in cnt.items():
        if len(ts)==2: pair=ts; break
    if pair is None: return None
    # path in B tree between pair[0],pair[1]
    adj={}
    for k,(a,b) in enumerate(E):
        if comp>>k&1:
            adj.setdefault(a,[]).append((b,k)); adj.setdefault(b,[]).append((a,k))
    par={pair[0]:(None,None)}; st=[pair[0]]
    while st:
        cur=st.pop()
        for w,k in adj.get(cur,[]):
            if w not in par: par[w]=(cur,k); st.append(w)
    if pair[1] not in par: return None
    path=[]; cur=pair[1]
    while par[cur][0] is not None:
        p,k=par[cur]; path.append(k); cur=p
    cross=[k for k in path if labA[E[k][0]]!=labA[E[k][1]]]
    return cross

n=7
E=[(3,4),(0,4),(3,5),(1,5),(3,6),(2,6),(0,3),(1,6),(2,4),(4,5)]
terms=(0,1,2)
L,R=enumerateLR(n,E,terms)
print("|L|",len(L),"|R|",len(R), "Delta", len(L)-len(R)/2)
od=collections.Counter(); idg=collections.Counter()
badout=[]; badin=[]
for (mask,comp,labA,labB) in L:
    res=outdeg(n,E,terms,mask,labB)
    cntv=sum(1 for r in res if r[3])
    od[cntv]+=1
    if cntv!=2: badout.append((mask,res))
for (mask,comp,labA,labB) in R:
    cross=indeg(n,E,terms,mask,comp,labA,labB)
    idg[len(cross)]+=1
    if len(cross)!=1: badin.append((mask,[E[k] for k in cross]))
print("outdeg dist",dict(od))
print("indeg dist",dict(idg))
print("num L with outdeg!=2:",len(badout))
for b in badout[:3]: print("  ",b)
print("num R with indeg!=1:",len(badin))
for b in badin[:6]: print("  ",b)
print("sum outdeg",sum(k*v for k,v in od.items()),"sum indeg",sum(k*v for k,v in idg.items()))
