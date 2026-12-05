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

def analyze(n,E,terms):
    m=len(E); full=(1<<m)-1
    rows=[]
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
            rows.append((mask,dict(arms),dict(valids),sum(valids.values())))
    return rows

rng=random.Random(777)
seen=collections.Counter(); examples={}
tot=0
for trial in range(60):
    n=rng.choice([6,7]); m=2*n-4
    E=rand_graph(rng,n,m); terms=(0,1,2)
    rows=analyze(n,E,terms)
    for (mask,arms,valids,deg) in rows:
        tot+=1
        key=(tuple(sorted(arms.items())),tuple(sorted(valids.items())),deg)
        seen[key]+=1
        if key not in examples: examples[key]=(n,E,terms,mask,arms,valids,deg)
print("total L-colorings scanned",tot)
for key,c in seen.most_common(12):
    print(c,"arms",key[0],"valids",key[1],"outdeg",key[2])
