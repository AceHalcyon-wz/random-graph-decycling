# -*- coding: utf-8 -*-
# r1592i_bigstress.py : large-corpus forward-injectivity test with LEAF
# PLANTING (terminal g forced degree 1, neighbour non-terminal, simple graph).
# psi = minimal greedy absorption of u-w B-path, fewer-absorbed wins, tie->U.
# Corpora: planted-leaf randoms n=4..9, D=4..8 x many reps; theta/dense/chain
# adversarial families. JSON on stdout.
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

def delv(n, edges, z):
    mp=[x for x in range(n) if x!=z]; remap={old:i for i,old in enumerate(mp)}
    return len(mp), [(min(remap[a],remap[b]),max(remap[a],remap[b]))
                     for (a,b) in edges if a!=z and b!=z], remap

def path_in(n, E, mask, side, src, dst):
    m=len(E); adj={}
    for i,(a,b) in enumerate(E):
        if ((mask>>i)&1)==side:
            adj.setdefault(a,set()).add((b,i)); adj.setdefault(b,set()).add((a,i))
    par={src:None}; q=deque([src])
    while q:
        x=q.popleft()
        for (y,i) in adj.get(x,()):
            if y not in par:
                par[y]=(x,i); q.append(y)
    if dst not in par: return None
    path=[]; cur=dst
    while par[cur] is not None:
        x,i=par[cur]; path.append(i); cur=x
    return path[::-1]

def psi(n,E,mask,U,W):
    def absorb(path):
        nm=mask
        for i in path:
            la=labels_of(n,E,nm)
            if la[U]==la[W]: break
            if labels_of(n,E,nm|(1<<i)) is not None:
                nm|= (1<<i)
        return nm
    nmU=absorb(path_in(n,E,mask,0,U,W))
    nmW=absorb(path_in(n,E,mask,0,W,U))
    sU=bin(nmU^mask).count('1'); sW=bin(nmW^mask).count('1')
    return nmU if sU<=sW else nmW

def inj(n2,E2,U,W,P,out):
    m=len(E2); full=(1<<m)-1
    imgs={}; pos=0; coll=0; negmiss=0
    for mask in range(1<<m):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,full^mask)
        if lb is None: continue
        if la[U]!=la[W] and lb[P]==lb[U]==lb[W]:
            pos+=1
            nm=psi(n2,E2,mask,U,W)
            la2=labels_of(n2,E2,nm); lb2=labels_of(n2,E2,full^nm)
            ineg=la2[U]==la2[W] and (la2[P]!=la2[U] or not(lb2[P]==lb2[U]==lb2[W]))
            if not ineg:
                negmiss+=1
                if out and len(out['neg_examples'])<3:
                    out['neg_examples'].append((n2,E2,U,W,P,mask,nm)); continue
            if nm in imgs:
                coll+=1
                if out and len(out['coll_examples'])<3:
                    out['coll_examples'].append((n2,E2,U,W,P,imgs[nm],mask,nm))
            else:
                imgs[nm]=mask
    return pos,coll,negmiss

def main():
    rng=Rng(20261105)
    out=dict(graphs=0,pos=0,coll=0,negmiss=0,coll_examples=[],neg_examples=[])
    def run(n,E):
        # require: simple; vertex 0 has degree 1 with non-terminal neighbour;
        if len(set(E))!=len(E): return
        d=[0]*n
        for a,b in E: d[a]+=1; d[b]+=1
        if d[0]!=1: return
        nb=[b if a==0 else a for (a,b) in E if a==0 or b==0][0]
        if nb in (1,2): return
        n2,E2,rm=delv(n,E,0)
        U,W,P=rm[2],rm[1],rm[nb]
        pos,coll,negmiss=inj(n2,E2,U,W,P,out)
        out['graphs']+=1; out['pos']+=pos; out['coll']+=coll; out['negmiss']+=negmiss
    # planted-leaf randoms
    for n in (4,5,6,7,8,9):
        for D in (4,5,6,7,8):
            m0=2*n-D
            if m0<2 or m0>n*(n-1)//2: continue
            for rep in range(45):
                # choose leaf neighbour q in 3..n-1, leaf edge (0,q);
                # remaining m0-1 edges among pairs (i,j), i,j>=1, no (0,*) pairs
                q=3+rng.below(n-3)
                rest=[(i,j) for i in range(1,n) for j in range(i+1,n)]
                E=[(0,q)]+[rng.choice(rest) for _ in range(m0-1)]
                E=[(0,q)]+[e for e in E[1:] if e!=(0,q)]
                while len(E)<m0:
                    e=rng.choice(rest)
                    if e not in E: E.append(e)
                run(n,E)
    # adversarial families (leaf planted at 0->q)
    fams=[]
    fams.append((7,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,3)]))
    fams.append((8,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,7),(7,4)]))
    fams.append((6,[(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]))
    fams.append((9,[(0,3),(3,4),(4,0),(1,4),(4,5),(5,1),(2,5),(5,6),(6,2)]))
    fams.append((7,[(0,3),(1,3),(2,3),(3,4),(4,5),(5,6)]))
    for n,E in fams: run(n,E)
    # dense with planted leaf
    for n in (5,6,7,8):
        E=[(i,j) for i in range(1,n) for j in range(i+1,n)]+[(0,3)]
        run(n,E)
    print('graphs',out['graphs'],'pos',out['pos'],'coll',out['coll'],'negmiss',out['negmiss'])
    for c in out['coll_examples']: print('COLL',c)
    for c in out['neg_examples']: print('NEGMISS',c)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
