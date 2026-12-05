# -*- coding: utf-8 -*-
import random, itertools
from fractions import Fraction

class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x: s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b
    def same(s,a,b): return s.f(a)==s.f(b)

def parts_of(k):
    def gen(i,mx,cur):
        if i==k:
            yield tuple(cur); return
        for b in range(mx+2):
            cur.append(b); yield from gen(i+1,max(mx,b),cur); cur.pop()
    return sorted(set(gen(0,-1,[])))

def canon(vec):
    ids={}; out=[]
    for x in vec:
        if x not in ids: ids[x]=len(ids)
        out.append(ids[x])
    return tuple(out)

def perm_part(p,sigma):
    k=len(p); q=[None]*k
    for i in range(k): q[sigma[i]]=p[i]
    return canon(q)

def typecounts(n,edges,terms):
    k=len(terms); PARTS=parts_of(k); P=len(PARTS); IDX={p:i for i,p in enumerate(PARTS)}
    m=len(edges); M={}
    for mask in range(1<<m):
        comp=(1<<m)-1-mask
        ok=True
        for sel in (mask,comp):
            d=DSU(n); good=True
            for e,(x,y) in enumerate(edges):
                if sel>>e&1:
                    if d.same(x,y): good=False; break
                    d.u(x,y)
            if not good: ok=False; break
        if not ok: continue
        ps=[]
        for sel in (mask,comp):
            d=DSU(n)
            for e,(x,y) in enumerate(edges):
                if sel>>e&1: d.u(x,y)
            lab={}; out=[]
            for t in terms:
                r=d.f(t)
                if r not in lab: lab[r]=len(lab)
                out.append(lab[r])
            ps.append(canon(out))
        i,j=IDX[ps[0]],IDX[ps[1]]
        if i>j: i,j=j,i
        M[(i,j)]=M.get((i,j),0)+1
    return M,PARTS

def rand_graph(rng,n,m):
    edges=set()
    for v in range(1,n):
        u=rng.randrange(v); edges.add((min(u,v),max(u,v)))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    for e in allp:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)

def orbit_setup(k,PARTS):
    P=len(PARTS)
    IDX={p:i for i,p in enumerate(PARTS)}
    perms=list(itertools.permutations(range(k)))
    def orbit_id(i,j):
        best=None
        for s in perms:
            a=PARTS.index if False else None
            pi=perm_part(PARTS[i],s); pj=perm_part(PARTS[j],s)
            ia=IDX[pi]; ib=IDX[pj]
            key=(min(ia,ib),max(ia,ib))
            if best is None or key<best: best=key
        return best
    orbs={}
    for i in range(P):
        for j in range(i,P):
            o=orbit_id(i,j)
            orbs.setdefault(o,[]).append((i,j))
    return orbs,IDX,perms

def nullspace(A,ncol):
    # A list of rows (Fraction), return basis of {v: A v = 0}
    M=[[Fraction(x) for x in row] for row in A]
    nrow=len(M); r=0; piv=[]
    for c in range(ncol):
        p=None
        for t in range(r,nrow):
            if M[t][c]!=0: p=t; break
        if p is None: continue
        M[r],M[p]=M[p],M[r]; pv=M[r][c]; M[r]=[x/pv for x in M[r]]
        for t in range(nrow):
            if t!=r and M[t][c]!=0:
                f=M[t][c]; M[t]=[a-f*b for a,b in zip(M[t],M[r])]
        piv.append(c); r+=1
        if r==nrow: break
    free=[c for c in range(ncol) if c not in piv]
    basis=[]
    for f in free:
        v=[Fraction(0)]*ncol; v[f]=Fraction(1)
        for t,c in enumerate(piv):
            v[c]=-M[t][f]
        basis.append(v)
    return basis,piv

rng=random.Random(20261028)
for k,trials_ns in [(5,[(6,8),(7,10),(8,12),(9,14)]),(6,[(7,10),(8,12),(9,14)])]:
    terms=tuple(range(k))
    PARTS=parts_of(k)
    globals()['IDX']={p:i for i,p in enumerate(PARTS)}
    orbs,IDX,perms=orbit_setup(k,PARTS)
    ol=list(orbs.keys())
    print('=== k=%d #partitions=%d #orbits=%d'%(k,len(PARTS),len(ol)))
    rows=[]
    for (n,m) in trials_ns:
        for t in range(8):
            E=rand_graph(rng,n,m)
            M,PARTS2=typecounts(n,E,terms)
            vec=[Fraction(0)]*len(ol)
            oidx={o:i for i,o in enumerate(ol)}
            for o,(members) in orbs.items():
                s=sum(M.get((min(i,j),max(i,j)),0) for (i,j) in members)
                vec[oidx[o]]=Fraction(s)
            rows.append(vec)
    # restrict to coordinates that are not identically zero over sample
    live=[c for c in range(len(ol)) if any(r[c]!=0 for r in rows)]
    print('  rows',len(rows),'live orbits:',len(live))
    A=[[rows[t][c] for c in live] for t in range(len(rows))]
    basis,piv=nullspace(A,len(live))
    print('  rank',len(piv),'nullity',len(basis))
    for b in basis:
        supp=[(live[i],b[i]) for i in range(len(live)) if b[i]!=0]
        print('   REL orbits',len(supp))
        for (c,co) in supp:
            i,j=ol[c]
            print('     coef',co,' orbit rep',PARTS[i],PARTS[j],' orbit size',len(orbs[ol[c]]))
