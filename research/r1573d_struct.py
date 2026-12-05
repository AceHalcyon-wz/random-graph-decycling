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

def steiner(n,edges,mask,terms):
    adj={}
    for k,(u,v) in enumerate(edges):
        if mask>>k&1:
            adj.setdefault(u,[]).append((v,k)); adj.setdefault(v,[]).append((u,k))
    # mark edges on paths between all terminal pairs: use BFS parent from each terminal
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

n=6
E=[(0,1),(1,2),(2,3),(3,4),(4,5),(0,3),(1,4),(2,5)]
terms=(0,2,4)
m=len(E); full=(1<<m)-1
Lc=[]
for mask in range(1<<m):
    okA,labA,cA=comps(n,E,mask)
    if not okA: continue
    comp=full^mask
    okB,labB,cB=comps(n,E,comp)
    if not okB: continue
    if cA+cB!=4: continue
    pa=tuple(labA[t] for t in terms); pb=tuple(labB[t] for t in terms)
    if len(set(pa))==1 and len(set(pb))==3 and cA==1 and cB==3:
        Lc.append((mask,comp,labB))
print("L count",len(Lc))
for (mask,comp,labB) in Lc:
    T=steiner(n,E,mask,terms)
    def estr(ms): return [E[i] for i in range(m) if ms>>i&1]
    info=[]
    for e,(x,y) in enumerate(E):
        if not (mask>>e&1): continue
        if labB[x]==labB[y]: 
            tag="insB"
        else:
            # t(e)
            A2=mask^(1<<e)
            ok2,l2,c2=comps(n,E,A2)
            qa=tuple(l2[t] for t in terms)
            # lonely terminal
            from collections import Counter
            cnt=Counter(qa); lonely=[i for i in terms if cnt[qa[terms.index(i)]]==1]
            kk=[i for i in range(3) if i not in (labB[x],labB[y])]
            info.append((e,x,y,"cross","t=%s"%lonely,"k=%s"%(terms[kk[0]] if kk else None),"STEINER" if e in T else ""))
    print("A=",estr(mask)," Bcomps=",[labB[v] for v in range(n)]," T=",[E[e] for e in sorted(T)])
    for it in info: print("   ",it)
