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

def report(n,E,terms,verbose=True):
    m=len(E); full=(1<<m)-1
    out=[]; info=[]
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
            comp_of_term={t:labB[t] for t in terms}
            vlist=[]
            for e,(x,y) in enumerate(E):
                if not (mask>>e&1): continue
                if e not in T: continue
                if labB[x]==labB[y]: continue
                # t(e): side after removing e
                A2=mask^(1<<e); ok2,l2,c2=comps(n,E,A2)
                qa=[l2[t] for t in terms]
                from collections import Counter
                cnt=Counter(qa)
                lonely=[terms[i] for i in range(3) if cnt[qa[i]]==1]
                t=lonely[0]
                untouched=[tt for tt in terms if labB[tt] not in (labB[x],labB[y])]
                k=untouched[0]
                vlist.append((e,(x,y),t,k,t==k))
            valid=[v for v in vlist if not v[4]]
            out.append(len(valid))
            info.append((mask,valid,vlist))
    return out,info

n=7
E=[(3,4),(4,0),(3,5),(5,1),(3,6),(6,2),(0,1),(1,2),(0,2),(4,5)]
# true Y: median 3, arms via 4->0, 5->1, 6->2 ; plus extras
E=sorted(E)
print("n",n,"m",len(E),E)
out,info=report(n,E,(0,1,2))
print("L count",len(out),"outdeg dist",sorted(__import__("collections").Counter(out).items()))
for (mask,valid,vlist) in info[:4]:
    print("--- L coloring; valid edges:",[(v[1],v[2],v[3]) for v in valid])
    for v in vlist:
        print("    edge",v[1],"t=",v[2],"k=",v[3],"valid" if not v[4] else "")
