
# -*- coding: utf-8 -*-
# R1585: is corr = TOT - S_both always triangle-free in shape sense (i.e. u+v=0)?
import itertools, random, collections
def labels(n, edges, mask):
    par=list(range(n))
    def f(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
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
    return out
def sgn(tA,tB):
    if tA==(0,1,2) and tB==(0,0,0): return 1
    if (tA,tB) in (((0,1,1),(0,0,1)), ((0,1,1),(0,1,0)), ((0,0,1),(0,1,0))): return -1
    return 0
def Sboth(n,edges,force=None):
    m=len(edges); u=v=0
    for mask in range(1<<m):
        if force:
            bad=False
            for ei,b in force.items():
                if ((mask>>ei)&1)!=b: bad=True;break
            if bad: continue
        labA=labels(n,edges,mask)
        if len(set(labA))!=n-bin(mask).count('1'): continue
        compB=bin(((1<<m)-1)^mask).count('1')
        labB=labels(n,edges,((1<<m)-1)^mask)
        if len(set(labB))!=n-compB: continue
        t=sgn((labA[0],labA[1],labA[2]),(labB[0],labB[1],labB[2]))
        if t==0: continue
        cA=len(set(labA)); cB=len(set(labB))
        if (cA,cB)==(3,1): u+=t
        elif (cA,cB)==(2,2): v+=t
    return u,v
def delv(n,edges,z):
    E=[]; nbr=[]
    for (a,b) in edges:
        if a==z: nbr.append(b); continue
        if b==z: nbr.append(a); continue
        E.append((a if a<z else a-1, b if b<z else b-1))
    return n-1,E,sorted(x if x<z else x-1 for x in nbr)
def ptree(vs): return [(vs[i],vs[i+1]) for i in range(len(vs)-1)]
def TOT(n,edges,z):
    n2,rest,nbr=delv(n,edges,z); d=len(nbr); U=V=0; pairs=0
    for r in range(1,d//2+1):
        for F in itertools.combinations(nbr,r):
            Fc=tuple(x for x in nbr if x not in F)
            tF=list(ptree(list(F))); tG=list(ptree(list(Fc)))
            for (first,second) in ((tF,tG),(tG,tF)):
                E2=list(rest)+first+second; k=len(rest)
                force={}
                for i in range(k,k+len(first)): force[i]=1
                for i in range(k+len(first),k+len(first)+len(second)): force[i]=0
                a,b=Sboth(n2,E2,force); U+=a; V+=b
            pairs+=1
    return U,V,pairs
random.seed(11)
allE=None
stats=collections.Counter(); bad=[]
cases=0
for trial in range(600):
    n=7 if trial%2 else 6
    m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allE); E=allE[:m]
    if len(set(E))<m: continue
    deg=collections.Counter()
    for (a,b) in E: deg[a]+=1; deg[b]+=1
    zs=[z for z in range(3,n) if deg[z]==4]
    if not zs: continue
    z=zs[0]
    u,v=Sboth(n,E); U,V,pairs=TOT(n,E,z)
    cu,cv=U-u,V-v
    cases+=1
    stats[('shape_corr' if cu+cv==0 else 'NOTshape')]+=1
    if cu+cv!=0: bad.append((n,E,z,(u,v),(U,V),(cu,cv)))
    if cases>=40: break
print('cases',cases,dict(stats))
for b in bad[:3]: print('BAD',b)
