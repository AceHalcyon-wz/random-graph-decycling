
# -*- coding: utf-8 -*-
# r1580a_shape.py : (1) correct Delta convention check on small n; (2) test S^A_e vs S^B_e on level-4 graphs;
# (3) test degree-3 forced-split decomposition.
import itertools, random, sys
TOP=(0,0,0); TT1=(0,0,1); TT2=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
SGN={(BOT,TOP):1,(PA,TT1):-1,(PA,TT2):-1,(TT1,TT2):-1}

def labels(n,edges,mask):
    par=list(range(n))
    def find(a):
        while par[a]!=a:
            par[a]=par[par[a]]; a=par[a]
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
    """returns (u,v): coeffs of x^3 y and x^2 y^2 in S_both, restricted to colorings satisfying require=[(idx,0/1)]"""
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
        else: print('  !! unexpected c pair',cA,cB)
    return (u,v)

def show(n,edges,extra=''):
    uv=Spoly(n,edges)
    print('  n=%d m=%d E=%s S_both=%d*x^3y+%d*x^2y^2 Delta=%d %s'%(n,len(edges),edges,uv[0],uv[1],uv[0]+uv[1],extra))
    return uv

print('=== PART A: small n level-4 (correct Delta = u+v) ===')
print(' n=3, m=2 (all 3 simple graphs):')
for E in itertools.combinations([(0,1),(0,2),(1,2)],2): show(3,list(E))
print(' n=4, m=4 (all 15 simple graphs):')
bad=0
for E in itertools.combinations([(i,j) for i in range(4) for j in range(i+1,4)],4):
    uv=Spoly(4,list(E))
    if uv[0]+uv[1]!=0:
        bad+=1; print('  VIOLATION',E,uv)
print('  n=4 violations of Delta=0:',bad,'/15   shape ok:',15-bad)

print()
print('=== PART B: S^A_e vs S^B_e on level-4 graphs ===')
rng=random.Random(20261107)
cases=0; eq=0; diffshape=0; samples=[]
for trial in range(60):
    n=rng.choice([4,5,6])
    m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    if m>len(allE): continue
    E=rng.sample(allE,m)
    tot=Spoly(n,E)
    for e in range(m):
        a=Spoly(n,E,require=((e,1),)); b=Spoly(n,E,require=((e,0),))
        assert (a[0]+b[0],a[1]+b[1])==tot
        cases+=1
        d=(a[0]-b[0],a[1]-b[1])
        if d==(0,0): eq+=1
        if d[0]+d[1]==0: diffshape+=1
        if len(samples)<6: samples.append((n,E,e,a,b,d))
print(' cases',cases,'S^A==S^B:',eq,'diff has shape(u+v=0):',diffshape)
for s in samples: print('  n=%d e=%d A=%s B=%s diff=%s'%(s[0],s[2],s[3],s[4],s[5]))

print()
print('=== PART C: degree-3 forced-split decomposition at level 4 ===')
rng=random.Random(20261108)
def build_deg3():
    # start from level-4 graph H0 on n-1 vertices, m-2 edges, then split a nonterminal? simpler: build G with n vertices, z=n-1 degree 3
    for _ in range(400):
        n=rng.choice([5,6,7])
        z=n-1
        nb=rng.sample(list(range(0,3))+[v for v in range(3,z)],3) if z>3 else [0,1,2]
        nb=rng.sample(range(0,z),3)
        base=[(i,j) for i in range(z) for j in range(i+1,z)]
        need=2*n-4-3
        if need<0 or need>len(base): continue
        Es=rng.sample(base,need)+[(z,x) for x in nb]
        return n,Es,z,nb
    return None
tests=0; fails=0
for _ in range(30):
    got=build_deg3()
    if got is None: continue
    n,E,z,nb=got
    if 2*n-4!=len(E): continue
    tot=Spoly(n,E)
    # z edges indices
    idx={}
    for i,(u,v) in enumerate(E):
        if u==z or v==z: idx[(u,v) if u!=z else (v,u)]=i
    # splits: F = subset of z-edges into A, 1<=|F|<=2
    acc=[0,0]
    for k in (1,2):
        for F in itertools.combinations(nb,k):
            # forced: edges in F -> A, others -> B
            req=[]
            for x in nb:
                req.append((idx[(x,z)], 1 if x in F else 0))
            # Ghat: G - z + trees on F and on nb\F
            Gz=[(min(u,v),max(u,v)) for (u,v) in E if u!=z and v!=z]
            for pairset in (F, tuple(x for x in nb if x not in F)):
                for a,b in zip(pairset, pairset[1:]):
                    Gz.append((min(a,b),max(a,b)))
            # map forced virtual edges: need indices; recompute require on Gz by matching virtual edges -- simpler: recompute directly
            # We'll instead compute forced sums by enumerating colorings of Ghat where the virtual edges are forced appropriately.
            # Identify virtual edge indices in Gz: they were appended last.
            nv=sum(len(ps)-1 for ps in (F, tuple(x for x in nb if x not in F)) if len(ps)>=2)
            req2=[] if nv==0 else [(len(Gz)-nv+i, 1) for i in range(nv)]
            # careful: virtual tree edges appended in order; F's tree edges forced A, other tree edges forced B
            nvF=max(0,len(F)-1); nvG=max(0,3-len(F)-1)
            start=len(Gz)-nvF-nvG
            req2=[(start+i,1) for i in range(nvF)]+[(start+nvF+i,0) for i in range(nvG)]
            s=Spoly(n-1,Gz,require=tuple(req2)) if nvF+nvG>0 else Spoly(n-1,Gz)
            acc[0]+=s[0]; acc[1]+=s[1]
    tests+=1
    if (acc[0],acc[1])!=tot:
        fails+=1; print('  FAIL n=%d nb=%s tot=%s acc=%s'%(n,nb,tot,acc))
print(' deg3 decomposition: tests',tests,'fails',fails)
