# -*- coding: utf-8 -*-
import random, json, collections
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
def steiner_edges(n,E,terms,mask):
    # edges of A=mask whose removal splits the terminals (i.e., on the Steiner subtree)
    out=[]
    for k in range(len(E)):
        if not (mask>>k&1): continue
        d=DSU(n)
        for kk,(x,y) in enumerate(E):
            if (mask>>kk&1) and kk!=k: d.u(x,y)
        g=set(d.f(t) for t in terms)
        if len(g)>=2: out.append(k)
    return out
def outdeg_detail(n,E,terms,mask,labB):
    valid=[]; cands=[]
    for k in steiner_edges(n,E,terms,mask):
        a,b=E[k]
        if labB[a]==labB[b]: continue
        d=DSU(n)
        for kk,(x,y) in enumerate(E):
            if (mask>>kk&1) and kk!=k: d.u(x,y)
        side={}
        for t in terms: side.setdefault(d.f(t),[]).append(t)
        tel=[grp[0] for grp in side.values() if len(grp)==1]
        if len(tel)!=1: continue
        t_e=tel[0]
        untouched=[t for t in terms if labB[t]!=labB[a] and labB[t]!=labB[b]]
        ok = (len(untouched)==1 and untouched[0]!=t_e)
        cands.append((E[k],t_e,untouched[0] if len(untouched)==1 else None,ok))
        if ok: valid.append(E[k])
    return valid,cands
def indeg_count(n,E,terms,mask,comp,labA,labB):
    cnt={}
    for t in terms: cnt.setdefault(labB[t],[]).append(t)
    pair=None
    for r,ts in cnt.items():
        if len(ts)==2: pair=ts; break
    if pair is None: return None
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
    # count edges on path that cross A comps
    return sum(1 for k in path if labA[E[k][0]]!=labA[E[k][1]])
def scan(n,E,terms):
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
    od=collections.Counter(); idg=collections.Counter(); narms=collections.Counter()
    minin=99
    for (mask,comp,labA,labB) in L:
        v,c=outdeg_detail(n,E,terms,mask,labB)
        od[len(v)]+=1
        # arm count = number of terminals with nonempty arm = count of edges in Steiner subtree's "arm structure"
        T=steiner_edges(n,E,terms,mask)
        # arm: group by lonely terminal
        armT=collections.Counter()
        for k in T:
            d=DSU(n)
            for kk,(x,y) in enumerate(E):
                if (mask>>kk&1) and kk!=k: d.u(x,y)
            side={}
            for t in terms: side.setdefault(d.f(t),[]).append(t)
            tel=[grp[0] for grp in side.values() if len(grp)==1]
            if len(tel)==1: armT[tel[0]]+=1
        narms[len(armT)]+=1
    for (mask,comp,labA,labB) in R:
        c=indeg_count(n,E,terms,mask,comp,labA,labB)
        idg[c]+=1; minin=min(minin,c)
    return dict(n=n,m=m,nL=len(L),nR=len(R),Delta=len(L)-len(R)/2,outdeg=dict(od),indeg=dict(idg),narms=dict(narms),min_indeg=minin)
def rand_graph_spread(rng,n,m):
    # random tree then extra edges, terminals spread as leaves attached to distinct hubs
    edges=set()
    perm=list(range(n)); rng.shuffle(perm)
    # tree
    for i in range(1,n):
        u=perm[rng.randrange(i)]
        edges.add((min(u,perm[i]),max(u,perm[i])))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    for e in allp:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)
def rand_graph_clustered(rng,n,m):
    edges=set()
    for v in range(1,n):
        u=rng.randrange(v); edges.add((min(u,v),max(u,v)))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    for e in allp:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)

rng=random.Random(777)
res=[]
# brute part: n=6, m=8 all graphs with terminal spread? too many. sample.
for trial in range(14):
    n=rng.choice([6,7]); m=2*n-4
    E=rand_graph_spread(rng,n,m)
    terms=(0,1,2)
    try:
        res.append(scan(n,E,terms))
    except Exception as ex:
        res.append(dict(err=str(ex)))
print(json.dumps(res,indent=0)[:4000])
json.dump(res,open("research/r1573m_scan.json","w"))
