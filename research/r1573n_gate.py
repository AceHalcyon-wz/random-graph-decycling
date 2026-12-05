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
def typepair(n,E,terms,maskA):
    m=len(E); maskB=((1<<m)-1)^maskA
    okA,labA,cA=comps(n,E,maskA)
    if not okA: return None
    okB,labB,cB=comps(n,E,maskB)
    if not okB: return None
    pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
    return dict(cA=cA,cB=cB,bA=len(set(pa)),bB=len(set(pb)),blocksA=blocks(pa),blocksB=blocks(pb),labA=labA,labB=labB)
def isL(tp): return tp and tp['bA']==1 and tp['bB']==3 and tp['cA']==1 and tp['cB']==3
def isR(tp): return tp and tp['bA']==2 and tp['bB']==2 and tp['blocksA']!=tp['blocksB']

def classify_down(n,E,terms,maskA,tp):
    # returns set of e (as edge tuple) predicted valid by criterion
    pred=set(); labB=tp['labB']
    for k,(a,b) in enumerate(E):
        if not (maskA>>k&1): continue
        if labB[a]==labB[b]: continue
        d=DSU(n)
        for kk,(x,y) in enumerate(E):
            if (maskA>>kk&1) and kk!=k: d.u(x,y)
        g=set(d.f(t) for t in terms)
        if len(g)<2: continue
        side={}
        for t in terms: side.setdefault(d.f(t),[]).append(t)
        tel=[grp[0] for grp in side.values() if len(grp)==1]
        if len(tel)!=1: continue
        t_e=tel[0]
        other=set(labB)-{labB[a],labB[b]}
        untouched=[t for t in terms if labB[t] in other]
        if len(untouched)==1 and untouched[0]!=t_e: pred.add(E[k])
    return pred

def actual_down(n,E,terms,maskA):
    # target (A-e, B+e) must be R-coloring
    m=len(E); act=set()
    for k in range(m):
        if not (maskA>>k&1): continue
        tgt=typepair(n,E,terms,(maskA ^ (1<<k)))
        if isR(tgt): act.add(E[k])
    return act

def classify_up(n,E,terms,maskA,tp):
    # A is maskA ; B = complement ; for e in B: valid iff e crosses A comps and on B path between pair
    m=len(E); maskB=((1<<m)-1)^maskA
    labA=tp['labA']; labB=tp['labB']
    cnt={}
    for t in terms: cnt.setdefault(labB[t],[]).append(t)
    pair=None
    for r,ts in cnt.items():
        if len(ts)==2: pair=ts; break
    if pair is None: return set()
    adj={}
    for k,(a,b) in enumerate(E):
        if maskB>>k&1:
            adj.setdefault(a,[]).append((b,k)); adj.setdefault(b,[]).append((a,k))
    par={pair[0]:(None,None)}; st=[pair[0]]
    while st:
        cur=st.pop()
        for w,k in adj.get(cur,[]):
            if w not in par: par[w]=(cur,k); st.append(w)
    path=[]; cur=pair[1]
    while par[cur][0] is not None:
        p,k=par[cur]; path.append(k); cur=p
    return set(E[k] for k in path if labA[E[k][0]]!=labA[E[k][1]])

def actual_up(n,E,terms,maskA):
    m=len(E); act=set()
    for k in range(m):
        if (maskA>>k&1): continue
        tgt=typepair(n,E,terms,(maskA ^ (1<<k)))  # move e into A
        if isL(tgt): act.add(E[k])
    return act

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

rng=random.Random(31337)
tests=0; faild=0; failu=0
nLtot=0;nRtot=0
for trial in range(60):
    n=rng.choice([5,6,7,8]); m=2*n-4
    E=rand_graph(rng,n,m); terms=(0,1,2)
    mm=len(E)
    for mask in range(1<<mm):
        tp=typepair(n,E,terms,mask)
        if isL(tp):
            nLtot+=1
            p=classify_down(n,E,terms,mask,tp); a=actual_down(n,E,terms,mask)
            tests+=1
            if p!=a: faild+=1
        elif isR(tp):
            nRtot+=1
            p=classify_up(n,E,terms,mask,tp); a=actual_up(n,E,terms,mask)
            if p!=a: failu+=1
print(json.dumps(dict(trials=60,L=tot if False else nLtot,R=nRtot,tests_down=tests,fail_down=faild,fail_up=failu)))
