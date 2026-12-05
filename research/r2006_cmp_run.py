# -*- coding: utf-8 -*-
import sys, math, random, itertools, json
sys.path.insert(0,'research')
from r2005_cmformula_fixed import EX_l
def sample_cm(n,d,rng):
    stubs=[v for v in range(n) for _ in range(d)]; rng.shuffle(stubs)
    A=[[0]*n for _ in range(n)]
    for i in range(0,len(stubs),2):
        u,v=stubs[i],stubs[i+1]
        if u==v: A[u][u]+=1
        else: A[u][v]+=1; A[v][u]+=1
    return A
def analyse(A,sub):
    m=len(sub); edges=[]; loops=0
    for i in range(m):
        u=sub[i]
        if A[u][u]>0: loops+=A[u][u]
        for j in range(i+1,m):
            for _ in range(A[u][sub[j]]): edges.append((i,j))
    par=list(range(m))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (i,j) in edges:
        a,b=f(i),f(j)
        if a!=b: par[a]=b
    comps={}
    for i in range(m): comps.setdefault(f(i),[]).append(i)
    ec={r:0 for r in comps}
    for (i,j) in edges: ec[f(i)]+=1
    for i in range(m):
        if A[sub[i]][sub[i]]>0: ec[f(i)]+=A[sub[i]][sub[i]]
    for r,vs in comps.items():
        if ec[r]!=len(vs): return (False,0,None)
    if len(comps)!=1: return (True,len(comps),None)
    deg={}
    for i in range(m):
        u=sub[i]; dg=0
        for j in range(m):
            if j!=i: dg+=A[u][sub[j]]
        deg[i]=dg
        if A[u][u]>0: deg[i]+=2*A[u][u]
    alive=set(range(m)); changed=True
    while changed:
        changed=False
        for i in list(alive):
            if deg[i]==1:
                alive.discard(i); changed=True
                for j in alive:
                    if A[sub[i]][sub[j]]>0: deg[j]-=A[sub[i]][sub[j]]
    return (True,1,len(alive))
def mc(n,d,G,seed):
    k=n*d//(2*d-2); rng=random.Random(seed)
    subs=list(itertools.combinations(range(n),k))
    tot=0.0; single=0.0; per={}
    for _ in range(G):
        A=sample_cm(n,d,rng)
        for sub in subs:
            ok,nc,L=analyse(A,sub)
            if not ok: continue
            tot+=1
            if nc==1:
                single+=1; per[L]=per.get(L,0)+1
    return k,tot/G,single/G,{L:v/G for L,v in sorted(per.items())}
res={}
for (n,d,G,seed) in [(6,4,6000,21),(9,4,4000,22),(12,4,2500,23),(15,4,400,24),(8,3,4000,25),(12,3,1200,26)]:
    k,tot,single,per=mc(n,d,G,seed)
    form=[EX_l(d,n,L) for L in range(1,k+1)]
    fper={L+1:v for L,v in enumerate(form)}
    print('n=%d d=%d k=%d | MC tot=%.4f single=%.4f | FM single=%.4f'%(n,d,k,tot,single,sum(form)))
    print('   MC per-L: '+' '.join('L%d:%.4f'%(L,v) for L,v in per.items()))
    print('   FM per-L: '+' '.join('L%d:%.4f'%(L,v) for L,v in fper.items()))
    res['%d_%d'%(n,d)]={'k':k,'mc_tot':tot,'mc_single':single,'mc_per':per,'fm_per':fper,'fm_single':sum(form)}
json.dump(res,open('logs/r2006_cm_cmp.json','w'))
