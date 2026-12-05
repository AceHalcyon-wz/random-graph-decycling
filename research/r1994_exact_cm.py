# -*- coding: utf-8 -*-
import itertools, math
from fractions import Fraction

def all_pairings(stubs):
    # stubs: list of ints, generate all perfect matchings as frozenset of pairs
    if not stubs:
        yield ()
        return
    a=stubs[0]
    for i in range(1,len(stubs)):
        b=stubs[i]
        rest=stubs[1:i]+stubs[i+1:]
        for m in all_pairings(rest):
            yield ((a,b),)+m

def build(n,d,pairs):
    adj=[[0]*n for _ in range(n)]
    for a,b in pairs:
        u,v=divmod(a,d); x,y=divmod(b,d)
        if u==v: adj[u][u]+=2
        else:
            adj[u][x if False else v]+=1; adj[v][u]+=1
    return adj

def comps_uni(adj,k_set,n):
    # count components; for each count e and v; unicyclic iff e==v per comp
    nodes=sorted(k_set); idx={v:i for i,v in enumerate(nodes)}
    seen=set(); bad=False; cyc=0
    for v in nodes:
        if v in seen: continue
        stack=[v]; vs=[]; seen.add(v)
        while stack:
            x=stack.pop(); vs.append(x)
            for y in nodes:
                if adj[x][y] and y not in seen:
                    seen.add(y); stack.append(y)
        e=0
        for x in vs:
            for y in vs:
                if x<y: e+=adj[x][y]
        if e!=len(vs): bad=True; break
        if e==1 and len(vs)==1: cyc+=1
        else: cyc+=1
    return (not bad), len(nodes), cyc

def exact_enum(n,d):
    stubs=list(range(n*d))
    tot=0; cnt=0; X=0.0; Y={}
    for pairs in all_pairings(stubs):
        cnt+=1
        adj=[[0]*n for _ in range(n)]
        for a,b in pairs:
            u,v=divmod(a,d); x,y=divmod(b,d)
            adj[u][v]+=1; adj[v][u]+=1 if u!=v else 0
        # enumerate A subsets (equivalently B) 
        for A in itertools.combinations(range(n), n*d//(2*d-2)):
            B=[v for v in range(n) if v not in A]
            # B independent?
            if any(adj[u][v] for u in B for v in B if u<v): continue
            ok,_,c=comps_uni(adj,set(A),n)
            if ok:
                X+=1
                # unique cycle length: for pure cycle comps; compute cycle length
                # simple: count degrees; cycle len from component structure
                Y[len(A)]=Y.get(len(A),0)+1
    return cnt, X/cnt, {k:v/cnt for k,v in Y.items()}

for (n,d) in [(4,3)]:
    cnt,X,Y=exact_enum(n,d)
    print('n=%d d=%d  pairings=%d  E X_pf=%.6f'%(n,d,cnt,X))
