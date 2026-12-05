# -*- coding: utf-8 -*-
"""MC check of CM closed form: total pf sets, single-component, per-cycle-length."""
import random, math, sys
from math import comb, factorial
sys.path.insert(0,'research')
from r2001_cmformula2 import EX_l
def sample_cm(n,d,rng):
    stubs=[v for v in range(n) for _ in range(d)]
    rng.shuffle(stubs)
    A=[[0]*n for _ in range(n)]
    for i in range(0,len(stubs),2):
        u,v=stubs[i],stubs[i+1]
        if u==v: A[u][u]+=1
        else: A[u][v]+=1; A[v][u]+=1
    return A
def analyse(A,sub,n):
    """return (is_pf, ncomp, cyclen_or_None) for induced multigraph on sub (list of verts)."""
    idx={v:i for i,v in enumerate(sub)}; m=len(sub)
    # edges list with multiplicity, loops separate
    edges=[]; loops=0
    for i in range(m):
        u=sub[i]
        if A[u][u]>0:
            loops+=A[u][u]
        for j in range(i+1,m):
            w=sub[j]
            for _ in range(A[u][w]): edges.append((i,j))
    E=loops+len(edges)
    par=list(range(m))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (i,j) in edges:
        a,b=f(i),f(j)
        if a!=b: par[a]=b
    comps={}
    for i in range(m): comps.setdefault(f(i),[]).append(i)
    # edge count per component
    ec={r:0 for r in comps}
    for (i,j) in edges: ec[f(i)]+=1
    for i in range(m):
        if A[sub[i]][sub[i]]>0: ec[f(i)]+=A[sub[i]][sub[i]]
    ispf=True; cyc=None
    for r,vs in comps.items():
        if ec[r]!=len(vs): ispf=False
    if not ispf: return (False, len(comps), None)
    if len(comps)!=1: return (True, len(comps), None)
    # single component: find cycle length by peeling with multiplicity-aware degree
    deg={}
    for i in range(m):
        u=sub[i]; dg=0
        if A[u][u]>0: dg+=2*A[u][u]
        for j in range(m):
            if j!=i: dg+=A[u][sub[j]]
        deg[i]=dg
    alive=set(range(m))
    changed=True
    while changed:
        changed=False
        for i in list(alive):
            if deg[i]==1:
                alive.discard(i); changed=True
                for j in alive:
                    if A[sub[i]][sub[j]]>0:
                        deg[j]-=A[sub[i]][sub[j]]
                # i's edge used
    L=len(alive)
    return (True,1,L)
def run(n,d,G,seed):
    rng=random.Random(seed); k=n*d//(2*d-2)
    tot=0.0; single=0.0; per={}
    subs=list(__import__('itertools').combinations(range(n),k))
    for _ in range(G):
        A=sample_cm(n,d,rng)
        for sub in subs:
            ok,nc,L=analyse(A,sub,n)
            if not ok: continue
            tot+=1
            if nc==1:
                single+=1
                per[L]=per.get(L,0)+1
    return k,tot/G,single/G,{L:v/G for L,v in sorted(per.items())}
for (n,d,G,seed) in [(9,4,4000,11),(12,4,2500,12),(8,3,3000,13),(12,3,1500,14)]:
    k,tot,single,per=run(n,d,G,seed)
    form=[EX_l(d,n,L) for L in range(1,k+1)]
    print('n=%d d=%d k=%d  MC tot=%.4f single=%.4f | formula tot=%.4f single=%.4f'%(n,d,k,tot,single,sum(form),sum(form)))
    print('   MC per-L: '+' '.join('L%d:%.4f'%(L,v) for L,v in per.items()))
    print('   FM per-L: '+' '.join('L%d:%.4f'%(L+1,v) for L,v in enumerate(form)))
