# -*- coding: utf-8 -*-
# r1594a_deg3_2flip.py : (1) six-term S deg-3 split identity at ANY level:
#     S(U) =? sum_{pairs {i,j} of N(z)} S((U-z)+x_i x_j)   (simple distinct nb)
#     and the repeated-neighbour form S(U) =? 2 S((U-z)+xy).
# (2) <=2-flip Hall matching: L = (S,I)-colourings, R = negative colourings,
#     adjacency = reachable by <=2 valid single-edge flips through DF colourings.
# Deterministic xorshift; JSON on stdout.
import json
from collections import deque

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k
    def choice(self, seq): return seq[self.below(len(seq))]

SGN6 = {('S','I'):1,('P','T1'):-1,('P','T2'):-1,('T1','T2'):-1,('P','S'):-1,('P','P'):-1}

def labels_of(n, edges, mask):
    par = list(range(n))
    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv = find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; out=[0]*n
    for x in range(n):
        r=find(x)
        if r not in mp: mp[r]=len(mp)
        out[x]=mp[r]
    return out

def t3(la):
    a,b,c = la[0],la[1],la[2]
    if a==b==c: return 'I'
    if a==b: return 'T1'
    if a==c: return 'T2'
    if b==c: return 'P'
    return 'S'

def S6(n, edges):
    m=len(edges); full=(1<<m)-1; s=0
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        s+=SGN6.get((t3(la),t3(lb)),0)
    return s

def delv(n, edges, z):
    mp=[x for x in range(n) if x!=z]; remap={old:i for i,old in enumerate(mp)}
    return len(mp), [(min(remap[a],remap[b]),max(remap[a],remap[b]))
                     for (a,b) in edges if a!=z and b!=z], remap

def degrees(n, edges):
    d=[0]*n
    for a,b in edges: d[a]+=1; d[b]+=1
    return d

def kuhn(adj, nL):
    matchR={}
    def try_k(u, vis):
        for v in adj[u]:
            if v in vis: continue
            vis.add(v)
            if v not in matchR or try_k(matchR[v], vis):
                matchR[v]=u; return True
        return False
    sz=0
    for u in range(nL):
        if try_k(u,set()): sz+=1
    return sz

def part1():
    rng=Rng(20261109)
    out=dict(tests=0,distinct_fail=0,repeated_fail=0)
    for n in (5,6,7,8):
        for D in (4,5,6,7):
            m=2*n-D
            if m<3: continue
            for rep in range(30):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                d=degrees(n,E)
                for z in range(3,n):
                    if d[z]!=3: continue
                    zs=sorted([(a if b==z else b) for (a,b) in E if a==z or b==z])
                    n2,E2,rm=delv(n,E,z)
                    if len(set(zs))==3:
                        tot=0
                        for i,j in [(zs[0],zs[1]),(zs[0],zs[2]),(zs[1],zs[2])]:
                            tot+=S6(n2,E2+[(min(rm[i],rm[j]),max(rm[i],rm[j]))])
                        out['tests']+=1
                        if S6(n,E)!=tot:
                            out['distinct_fail']+=1
                            if out['distinct_fail']<=3:
                                print('DEG3 DISTINCT FAIL',n,D,E,'S',S6(n,E),'sum',tot)
                    elif len(set(zs))==2:
                        xs=[x for x in set(zs) if zs.count(x)==2]
                        ys=[x for x in set(zs) if zs.count(x)==1]
                        E3=E2+[(min(rm[xs[0]],rm[ys[0]]),max(rm[xs[0]],rm[ys[0]]))]
                        out['tests']+=1
                        if S6(n,E)!=2*S6(n2,E3):
                            out['repeated_fail']+=1
                            if out['repeated_fail']<=3:
                                print('DEG3 REPEATED FAIL',n,D,E,'S',S6(n,E),'2S',2*S6(n2,E3))
                    else:
                        out['tests']+=1
                        if S6(n,E)!=0:
                            out['repeated_fail']+=1
    return out

def part2():
    rng=Rng(20261110)
    out=dict(graphs=0,hall_fail=0,deficit=0,Ltot=0,matched=0)
    def run(n,E):
        m=len(E); full=(1<<m)-1
        L=[]; R=set(); eta={}
        for mask in range(1<<m):
            la=labels_of(n,E,mask)
            if la is None: continue
            lb=labels_of(n,E,full^mask)
            if lb is None: continue
            s=SGN6.get((t3(la),t3(lb)),0)
            eta[mask]=s
            if s==1: L.append(mask)
            elif s==-1: R.add(mask)
        # <=2-flip neighbourhood in DF colourings
        def flips(mask):
            res=[]
            for i in range(m):
                nm=mask^(1<<i)
                if nm in eta and eta[nm] is not None and labels_of(n,E,nm) is not None:
                    la=labels_of(n,E,nm); lb=labels_of(n,E,full^nm)
                    if la is not None and lb is not None:
                        res.append(nm)
            return res
        adj=[]
        for mask in L:
            nb=set()
            for f1 in flips(mask):
                if f1 in R: nb.add(f1)
                for f2 in flips(f1):
                    if f2 in R: nb.add(f2)
            adj.append(sorted(nb))
        idxR={v:i for i,v in enumerate(sorted(R))}
        adj2=[[idxR[v] for v in row] for row in adj]
        sz=kuhn(adj2,len(L))
        out['graphs']+=1; out['Ltot']+=len(L); out['matched']+=sz
        if sz<len(L):
            out['hall_fail']+=1; out['deficit']+=len(L)-sz
            if out['hall_fail']<=5: print('HALL2 FAIL',n,E,'L',len(L),'R',len(R),'match',sz)
    # corpora incl. the known single-flip failures and K13
    run(4,[(1,3),(2,3),(0,1)])
    run(4,[(2,3),(1,3),(0,3)])
    run(4,[(0,2),(1,3),(2,3)])
    run(4,[(1,3),(0,1),(2,3)])
    run(4,[(0,3),(1,3),(2,3)])   # K13 star
    for n in (4,5,6):
        for D in (4,5,6,7):
            m=2*n-D
            if m<1 or m>n*(n-1)//2: continue
            for rep in range(25):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                run(n,E)
    return out

def main():
    o1=part1(); print('DEG3:',o1)
    o2=part2(); print('FLIP2:',o2)
    print('JSON_BEGIN')
    print(json.dumps(dict(deg3=o1,flip2=o2),ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
