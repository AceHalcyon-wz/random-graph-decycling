
# -*- coding: utf-8 -*-
# R1582-D: pair recombination test with CORRECT ordered sgn
import itertools, random, collections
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
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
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
def path_tree(vs): return [(vs[i],vs[i+1]) for i in range(len(vs)-1)]
def del_vertex(n, edges, z):
    E=[]; nbr=[]
    for (u,v) in edges:
        if u==z: nbr.append(v); continue
        if v==z: nbr.append(u); continue
        E.append((u if u<z else u-1, v if v<z else v-1))
    return n-1, E, sorted(v if v<z else v-1 for v in nbr)
def pairsum(n, edges, z):
    n2, rest, nbr = del_vertex(n, edges, z)
    tot={}; pairs=0; d=len(nbr)
    for r in range(1,d//2+1):
        for F in itertools.combinations(nbr,r):
            Fc=tuple(x for x in nbr if x not in F)
            if len(Fc)==0: continue
            pairs+=1
            E2=list(rest)+path_tree(list(F))+path_tree(list(Fc))
            r2=Sboth(n2,E2)
            for k,v in r2.items(): tot[k]=tot.get(k,0)+v
    return tot,pairs,d
random.seed(11)
def randm(n,seed):
    random.seed(seed); m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    return random.sample(allE,m)
byd=collections.Counter(); diffs=[]
for trial in range(150):
    n=random.choice([6,7,8]); E=randm(n,4000+trial)
    deg=collections.Counter()
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    for z in range(3,n):
        if deg[z]>=2:
            rG=Sboth(n,E); tot,pairs,d=pairsum(n,E,z)
            same = uv(rG)==uv(tot)
            byd[(d,same)]+=1
            if not same: diffs.append((n,d,pairs,uv(rG),uv(tot)))
            break
print('by (d,same):',dict(byd))
print('diffs sample'); [print(x) for x in diffs[:8]]
# correction analysis for d=4 failures: is tot - rG proportional shape? print u,v of both
