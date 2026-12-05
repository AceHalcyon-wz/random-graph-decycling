
# -*- coding: utf-8 -*-
# R1584: gate R1580-A split identity for d=5,6 (level 4)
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
    mp={}; out=[0]*n
    for i in range(n):
        r=f(i)
        if r not in mp: mp[r]=len(mp)
        out[i]=mp[r]
    return out,len(mp)
def sgn(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def Sboth(n,edges,force=None):
    # force: dict edge_index -> required bit
    m=len(edges); full=(1<<m)-1; u=v=0
    for mask in range(1<<m):
        if force:
            ok=True
            for ei,b in force.items():
                if ((mask>>ei)&1)!=b: ok=False;break
            if not ok: continue
        labA,cA=labels(n,edges,mask)
        if cA!=n-bin(mask).count('1'): continue
        labB,cB=labels(n,edges,full^mask)
        if cB!=n-bin(full^mask).count('1'): continue
        t=sgn((labA[0],labA[1],labA[2]),(labB[0],labB[1],labB[2]))
        if t==0: continue
        if (cA,cB)==(3,1): u+=t
        elif (cA,cB)==(2,2): v+=t
        else: return ('BADLEVEL',cA,cB)
    return u,v
def del_vertex(n, edges, z):
    E=[]; nbr=[]
    for (u,v) in edges:
        if u==z: nbr.append(v); continue
        if v==z: nbr.append(u); continue
        E.append((u if u<z else u-1, v if v<z else v-1))
    return n-1, E, sorted(v if v<z else v-1 for v in nbr)
def path_tree(vs): return [(vs[i],vs[i+1]) for i in range(len(vs)-1)]
def split_sum(n,edges,z):
    n2,rest,nbr=del_vertex(n,edges,z); d=len(nbr); tot={}
    for r in range(1,d):
        for F in itertools.combinations(nbr,r):
            Fc=tuple(x for x in nbr if x not in F)
            E2=list(rest)+path_tree(list(F))+path_tree(list(Fc))
            k=len(rest)
            force={}
            for i in range(k,k+len(path_tree(list(F)))): force[i]=1
            for i in range(k+len(path_tree(list(F))), len(E2)): force[i]=0
            uv=Sboth(n2,E2,force)
            if isinstance(uv[0],str): return uv
            for (c1,c2) in [(3,1),(2,2)]:
                pass
            # accumulate both components
            tot['u']=tot.get('u',0)+uv[0]; tot['v']=tot.get('v',0)+uv[1]
    return tot
random.seed(5)
def randm(n,seed):
    random.seed(seed); m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    return random.sample(allE,m)
cases=0; ok=0; info=[]
for trial in range(400):
    n=8; E=randm(n,5000+trial)
    import collections
    deg=collections.Counter()
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    zs=[z for z in range(3,n) if deg[z]>=5]
    if not zs: continue
    z=zs[0]
    uv=Sboth(n,E); sp=split_sum(n,E,z)
    cases+=1
    good = (uv==(sp['u'],sp['v']))
    ok+= 1 if good else 0
    info.append((n,deg[z],uv,(sp['u'],sp['v']),good))
    if cases>=6: break
for x in info: print(x)
print('d>=5 split gate:',ok,'/',cases)
