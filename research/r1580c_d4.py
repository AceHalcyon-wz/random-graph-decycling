
# -*- coding: utf-8 -*-
# r1580c_d4.py : (a) general split identity at a degree-4 nonterminal vertex (14 forced terms);
# (b) leaf / isolated nonterminal at level 4 give S_both=0.
import itertools, random
TOP=(0,0,0); TT1=(0,0,1); TT2=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
SGN={(BOT,TOP):1,(PA,TT1):-1,(PA,TT2):-1,(TT1,TT2):-1}
def labels(n,edges,mask):
    par=list(range(n))
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; nxt=0; out=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        out[v]=mp[r]
    return out
def tp(l):
    a,b,c=l[0],l[1],l[2]
    if a==b==c: return TOP
    if a==b: return TT1
    if a==c: return TT2
    if b==c: return PA
    return BOT
def Spoly(n,edges,require=()):
    m=len(edges); full=(1<<m)-1; u=v=0
    for mask in range(1<<m):
        ok=True
        for idx,col in require:
            if ((mask>>idx)&1)!=col: ok=False; break
        if not ok: continue
        la=labels(n,edges,mask)
        if la is None: continue
        lb=labels(n,edges,full^mask)
        if lb is None: continue
        s=SGN.get((tp(la),tp(lb)),0)
        if s==0: continue
        cA=len(set(la)); cB=len(set(lb))
        if (cA,cB)==(3,1): u+=s
        elif (cA,cB)==(2,2): v+=s
    return (u,v)
def norm(E): return [tuple(sorted(e)) for e in E]
rng=random.Random(31415)
print('=== (a) degree-4 split identity (14 forced terms) ===')
tests=0; fails=0
for _ in range(12):
    n=rng.choice([6,7]); z=n-1
    if z<4: continue
    nb=rng.sample(range(z),4)
    base=[(i,j) for i in range(z) for j in range(i+1,z)]
    need=2*n-4-4
    if need<0 or need>len(base): continue
    E=norm(rng.sample(base,need)+[(z,x) for x in nb])
    tot=Spoly(n,E)
    idxz={x:i for i,(u,v) in enumerate(E) for x in ([u] if v==z else ([v] if u==z else []))}
    # build G-z
    Gz=norm([e for e in E if z not in e])
    acc=[0,0]
    d=4
    for k in (1,2,3):
        for F in itertools.combinations(nb,k):
            rest=[x for x in nb if x not in F]
            # Ghat = Gz + tree on F (k-1 edges) + tree on rest (d-k-1 edges)
            add=[]
            for S in (F,rest):
                for a,b in zip(S,S[1:]):
                    add.append(tuple(sorted((a,b))))
            Gh=Gz+add
            nvF=len(F)-1; nvR=len(rest)-1
            start=len(Gz)
            req=tuple([(start+i,1) for i in range(nvF)]+[(start+nvF+i,0) for i in range(nvR)])
            s=Spoly(n-1,norm(Gh),require=req)
            acc[0]+=s[0]; acc[1]+=s[1]
    tests+=1
    if tuple(acc)!=tot:
        fails+=1; print('  FAIL n=%d nb=%s tot=%s acc=%s'%(n,nb,tot,tuple(acc)))
print('  deg4 split identity: tests',tests,'fails',fails)

print()
print('=== (b) leaf / isolated nonterminal at level 4 => S_both = 0 ? ===')
leaf_cases=0; leaf_bad=0; iso_cases=0; iso_bad=0
for n in (5,6,7):
    m=2*n-4
    for _ in range(40):
        allE=[(i,j) for i in range(n) for j in range(i+1,n)]
        E=rng.sample(allE,m-1)  # then add one edge to a new leaf z
        z=max(max(e) for e in E)+1 if E else 3
        # pick z = n-1 as leaf: build base on n-1 vertices with m-1 edges
        E=[tuple(sorted(e)) for e in rng.sample([(i,j) for i in range(n-1) for j in range(i+1,n-1)],m-1)]
        E.append(tuple(sorted((n-1,E[0][0]))))
        # ensure z=n-1 has degree 1 and z>=3 (nonterminal)
        if n-1<3: continue
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if deg[n-1]!=1: continue
        leaf_cases+=1
        if Spoly(n,E)!=(0,0): leaf_bad+=1
for n in (5,6,7):
    m=2*n-4
    for _ in range(40):
        E=[tuple(sorted(e)) for e in rng.sample([(i,j) for i in range(n-1) for j in range(i+1,n-1)],m)]
        E=E+[]
        E=list(E)
        deg=[0]*n
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if deg[n-1]!=0: continue
        iso_cases+=1
        if Spoly(n,E)!=(0,0): iso_bad+=1
print('  leaf cases',leaf_cases,'bad',leaf_bad,'   isolated cases',iso_cases,'bad',iso_bad)
