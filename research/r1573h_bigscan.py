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
def blocks(p):
    d={}
    for i,x in enumerate(p): d.setdefault(x,[]).append(i)
    return frozenset(frozenset(v) for v in d.values())
def steiner(n,edges,mask,terms):
    adj={}
    for k,(u,v) in enumerate(edges):
        if mask>>k&1:
            adj.setdefault(u,[]).append((v,k)); adj.setdefault(v,[]).append((u,k))
    keep=set()
    for s in terms:
        par={s:(None,None)}; st=[s]
        while st:
            cur=st.pop()
            for w,k in adj.get(cur,[]):
                if w not in par:
                    par[w]=(cur,k); st.append(w)
        for t in terms:
            if t==s: continue
            cur=t
            while par[cur][0] is not None:
                keep.add(par[cur][1]); cur=par[cur][0]
    return keep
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

def run(n,E,terms,stats):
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
            T=steiner(n,E,mask,terms)
            arms=collections.Counter(); valids=collections.Counter()
            for e,(x,y) in enumerate(E):
                if not (mask>>e&1): continue
                if e not in T: continue
                A2=mask^(1<<e); ok2,l2,c2=comps(n,E,A2)
                qa=[l2[t] for t in terms]; cnt=collections.Counter(qa)
                lonely=[terms[i] for i in range(3) if cnt[qa[i]]==1]
                if len(lonely)!=1: continue
                t=lonely[0]; arms[t]+=1
                if labB[x]!=labB[y]:
                    untouched=[tt for tt in terms if labB[tt] not in (labB[x],labB[y])]
                    k=untouched[0]
                    if k!=t: valids[t]+=1
            stats["outdeg"][sum(valids.values())]+=1
            stats["narms"][len(arms)]+=1
            stats["perarm"][tuple(sorted(valids.values()))]+=1
            stats["armlens"][tuple(sorted(arms.values()))]+=1
            stats["L"]+=1
        elif len(set(pa))==2 and len(set(pb))==2 and blocks(pa)!=blocks(pb) and cA==2 and cB==2:
            stats["R"]+=1
            # indeg
            cnt=0
            for e,(x,y) in enumerate(E):
                if not (comp>>e&1): continue
                if labA[x]==labA[y]: continue
                A2=mask|(1<<e); B2=comp^(1<<e)
                okA2,lA2,cA2=comps(n,E,A2); okB2,lB2,cB2=comps(n,E,B2)
                if not(okA2 and okB2): continue
                qa=tuple(lA2[t] for t in terms); qb=tuple(lB2[t] for t in terms)
                if len(set(qb))==3 and len(set(qa))==1 and cA2==1 and cB2==3: cnt+=1
            stats["indeg"][cnt]+=1

rng=random.Random(20261031)
stats=dict(outdeg=collections.Counter(),narms=collections.Counter(),perarm=collections.Counter(),
           armlens=collections.Counter(),indeg=collections.Counter(),L=0,R=0)
ng=0
for trial in range(30):
    n=rng.choice([8,9,10]); m=2*n-4
    E=rand_graph(rng,n,m); terms=(0,1,2)
    run(n,E,terms,stats); ng+=1
print("graphs",ng,"L",stats["L"],"R",stats["R"],"R==2L?",stats["R"]==2*stats["L"])
print("outdeg",sorted(stats["outdeg"].items()))
print("narms",sorted(stats["narms"].items()))
print("armlens",sorted(stats["armlens"].items())[:12])
print("perarm",sorted(stats["perarm"].items())[:12])
print("indeg",sorted(stats["indeg"].items()))
