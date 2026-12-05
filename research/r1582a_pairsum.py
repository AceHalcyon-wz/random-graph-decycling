
# -*- coding: utf-8 -*-
# R1582: does S_both(G) = sum over complement-pairs {F,Fbar} of S_both(Ghat_{F,Fbar}) ?
import itertools, random

def labels(n, edges, mask):
    par=list(range(n))
    def f(a):
        while par[a]!=a:
            par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            a,b=f(u),f(v)
            if a!=b: par[a]=b
    mp={}; out=[]
    for i in range(n):
        r=f(i)
        if r not in mp: mp[r]=len(mp)
        out.append(mp[r])
    return tuple(out), len(mp)

def sgn(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if tA==(0,1,1) and tB in ((0,0,1),(0,1,0)): return -1
    if tA in ((0,0,1),(0,1,0)) and tB==(0,1,1): return -1
    if tA==(0,0,1) and tB==(0,1,0): return -1
    if tA==(0,1,0) and tB==(0,0,1): return -1
    return 0

def Sboth(n, edges, terms=(0,1,2)):
    m=len(edges); full=(1<<m)-1; res={}
    for mask in range(1<<m):
        labA,cA=labels(n,edges,mask)
        if cA!=n-bin(mask).count('1'): continue
        labB,cB=labels(n,edges,full^mask)
        if cB!=n-bin(full^mask).count('1'): continue
        t=sgn(tuple(labA[x] for x in terms), tuple(labB[x] for x in terms))
        if t: res[(cA,cB)]=res.get((cA,cB),0)+t
    return res

def uv(res): return res.get((3,1),0), res.get((2,2),0)
def shape(res):
    u,v=uv(res); return u+v==0 and all(k in ((3,1),(2,2)) for k in res)

def path_tree(verts): return [(verts[i],verts[i+1]) for i in range(len(verts)-1)]

def del_vertex(n, edges, z):
    E=[]; nbr=[]
    for (u,v) in edges:
        if u==z: nbr.append(v); continue
        if v==z: nbr.append(u); continue
        E.append((u if u<z else u-1, v if v<z else v-1))
    return n-1, E, sorted(v if v<z else v-1 for v in nbr)

def test(n, edges, terms, z):
    n2, rest, nbr = del_vertex(n, edges, z)
    resG=Sboth(n,edges,terms)
    tot={}; pairs=0; d=len(nbr)
    for r in range(1,d//2+1):
        for F in itertools.combinations(nbr,r):
            Fc=tuple(x for x in nbr if x not in F)
            if len(Fc)==0: continue
            pairs+=1
            E2=list(rest)+path_tree(list(F))+path_tree(list(Fc))
            r2=Sboth(n2,E2,terms)
            for k,v in r2.items(): tot[k]=tot.get(k,0)+v
    same=all(resG.get(k,0)==tot.get(k,0) for k in set(resG)|set(tot))
    return resG,tot,pairs,same,d

random.seed(7)
def rand_level4(n, seed):
    random.seed(seed)
    m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    return random.sample(allE,m)

cases=0; ok=0; diffs=[]; shpG=0; shpTot=0
for trial in range(60):
    n=random.choice([6,7,8]); E=rand_level4(n,1000+trial)
    deg={i:0 for i in range(n)}
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    cand=[v for v in range(3,n) if deg[v]>=2]
    if not cand: continue
    z=random.choice(cand)
    resG,tot,pairs,same,d=test(n,E,(0,1,2),z)
    cases+=1; ok+= 1 if same else 0
    if shape(resG): shpG+=1
    if shape(tot): shpTot+=1
    if not same: diffs.append((n,d,pairs,uv(resG),uv(tot)))
print('cases',cases,'PAIRSUM_SAME',ok)
print('shape G',shpG,'shape TOT',shpTot)
print('first diffs',diffs[:5])
# breakdown by d
import collections
byd=collections.Counter()
for trial in range(120):
    n=random.choice([6,7,8]); E=rand_level4(n,3000+trial)
    deg={i:0 for i in range(n)}
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    for z in range(3,n):
        if deg[z]>=2:
            resG,tot,pairs,same,d=test(n,E,(0,1,2),z)
            byd[(d,same)]+=1
            break
print('by degree (d,same):',dict(byd))
