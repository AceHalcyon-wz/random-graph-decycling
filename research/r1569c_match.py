import itertools, random
exec(open('research/r1569a_support.py').read().split('n,E=cube()')[0])

def comp_info(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if not (mask>>i)&1: continue
        ru,rv=find(u),find(v)
        if ru==rv: return None
        par[ru]=rv
    return [find(v) for v in range(n)]

def typ(lab, T):
    g,a,b=T; lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

def analyze(n, edges, T):
    m=len(edges); full=(1<<m)-1
    src=[]; neg=[]; zero=[]
    for mask in range(1<<m):
        A=comp_info(n,edges,mask)
        if A is None: continue
        B=comp_info(n,edges,full^mask)
        if B is None: continue
        ta=typ(A,T); tb=typ(B,T)
        if (ta,tb)==('S','I'): src.append(mask)
        elif (ta,tb) in [('P','T1'),('P','T2'),('T1','T2')]: neg.append(mask)
        elif (ta,tb) in [('T1','T1'),('T2','T2'),('P','P')]: zero.append(mask)
    return src,neg,zero

def flip(n,edges,mask,i):
    return mask ^ (1<<i)

def hops(n,edges,mask,T):
    # returns list of (i, newmask, newtype) for single-edge flips keeping both forests
    m=len(edges); full=(1<<m)-1; out=[]
    for i in range(m):
        nm=flip(n,edges,mask,i)
        A=comp_info(n,edges,nm)
        if A is None: continue
        B=comp_info(n,edges,full^nm)
        if B is None: continue
        out.append((i,nm,(typ(A,T),typ(B,T))))
    return out

n,E=cube(); T=(0,3,5); m=len(E)
src,neg,zero=analyze(n,E,T)
print('|S|',len(src),'|N|',len(neg),'|Z|',len(zero))
# build bipartite adjacency: source -> negative targets at distance 1
adj={}
for s in src:
    lst=[]
    for (i,nm,ty) in hops(n,E,s,T):
        if ty in [('P','T1'),('P','T2'),('T1','T2')]: lst.append((i,nm))
    adj[s]=lst
degs=sorted(len(v) for v in adj.values())
print('source degrees (neg neighbors)', {d:degs.count(d) for d in set(degs)})
# Hopcroft-Karp matching size
def hopcroft_karp(adj, rights):
    matchR={}
    def try_kuhn(u,seen):
        for (i,v) in adj[u]:
            if v in seen: continue
            seen.add(v)
            if v not in matchR or try_kuhn(matchR[v],seen):
                matchR[v]=u; return True
        return False
    size=0
    for u in sorted(adj):
        if try_kuhn(u,set()): size+=1
    return size
import sys
sys.setrecursionlimit(100000)
matchsz=hopcroft_karp(adj,set())
print('max matching', matchsz, 'of', len(src))