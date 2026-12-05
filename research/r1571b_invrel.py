# -*- coding: utf-8 -*-
import random, itertools, sys
from fractions import Fraction

def gen(i,mx,cur):
    if i==4:
        yield tuple(cur); return
    for b in range(mx+2):
        cur.append(b); yield from gen(i+1,max(mx,b),cur); cur.pop()
PARTS=sorted(set(gen(0,-1,[]))); P=len(PARTS); idx={p:i for i,p in enumerate(PARTS)}
def nm(p):
    blocks={}
    for pos,lab in enumerate(p): blocks.setdefault(lab,[]).append(pos+1)
    return '|'.join(''.join(str(x) for x in blocks[k]) for k in sorted(blocks))
NAMES=[nm(p) for p in PARTS]
def nblocks(p): return len(set(p))
TOPB=idx[(0,0,0,0)]; BOT=idx[(0,1,2,3)]

class DSU:
    def __init__(s,n): s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x: s.p[x]=s.p[s.p[x]]; x=s.p[x]
        return x
    def u(s,a,b):
        a=s.f(a); b=s.f(b)
        if a!=b: s.p[a]=b
    def same(s,a,b): return s.f(a)==s.f(b)

def part_of(n,edges,mask,terms):
    d=DSU(n)
    for k,(x,y) in enumerate(edges):
        if mask>>k&1: d.u(x,y)
    lab={}; out=[]
    for t in terms:
        r=d.f(t)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    # canonicalize by first appearance
    ids={}; canon=[]
    for x in out:
        if x not in ids: ids[x]=len(ids)
        canon.append(ids[x])
    return tuple(canon)

def acyclic(n,edges,mask):
    d=DSU(n)
    for k,(x,y) in enumerate(edges):
        if mask>>k&1:
            if d.same(x,y): return False
            d.u(x,y)
    return True

def typecounts(n,edges,terms):
    m=len(edges); M=[[0]*P for _ in range(P)]
    for mask in range(1<<m):
        if not acyclic(n,edges,mask): continue
        comp=(1<<m)-1-mask
        if not acyclic(n,edges,comp): continue
        pa=part_of(n,edges,mask,terms); pb=part_of(n,edges,comp,terms)
        i,j=idx[pa],idx[pb]
        if i>j: i,j=j,i
        M[i][j]+=1
    return M

def check_invariant(M,verbose=False):
    # relation: sum_{tau in T} N[TOP,tau] = sum_{beta<beta' in B} N + sum_{MM pairs} N
    T=[i for i in range(P) if nblocks(PARTS[i])==3]
    B=[i for i in range(P) if nblocks(PARTS[i])==2]
    MM=[]
    for i in B:
        blocks={}
        for pos,lab in enumerate(PARTS[i]): blocks.setdefault(lab,[]).append(pos)
        if all(len(v)==2 for v in blocks.values()): MM.append(i)
    lhs=sum(M[min(TOPB,t)][max(TOPB,t)] for t in T)
    rhs=0
    for a in range(len(B)):
        for b in range(a+1,len(B)):
            i,j=B[a],B[b]; val=M[min(i,j)][max(i,j)]
            rhs+=val*2 if (i in MM and j in MM) else val
    if verbose: print('LHS(1,3层)=',lhs,' RHS(2,2层加权)=',rhs,' T=',len(T),'B=',len(B),'MM=',len(MM))
    return lhs-rhs

def rand_graph(rng,n,terms,extra=0):
    # base: random spanning tree over 0..n-1, then add edges until m=2n-4
    m=2*n-4
    edges=set()
    for v in range(1,n):
        u=rng.randrange(v); edges.add((u,v))
    allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allpairs)
    for e in allpairs:
        if len(edges)>=m: break
        edges.add(e)
    return sorted(edges)

rng=random.Random(20261026)
tot=0; bad=0
for n in [5,6,7,8,9,10]:
    trials=1 if n>=9 else 2
    for t in range(trials):
        terms=(0,1,2,3)
        E=rand_graph(rng,n,terms)
        if len(E)!=2*n-4: continue
        M=typecounts(n,E,terms)
        d=check_invariant(M)
        tot+=1
        if d!=0:
            bad+=1; print('FAIL n=',n,'E=',E,'diff=',d)
        else:
            print('ok n=',n,'m=',len(E),'E=',E)
print('total',tot,'fails',bad)
