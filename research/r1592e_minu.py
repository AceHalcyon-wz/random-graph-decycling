# -*- coding: utf-8 -*-
# r1592e_minu.py : V2_minU injection with domain filters (leaf neighbour P
# distinct from the two other terminals = the (CS)-relevant attachment), plus
# combined "minU OR minW pick-least-absorbed" variant. Deterministic xorshift.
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

def degrees(n, edges):
    d=[0]*n
    for a,b in edges: d[a]+=1; d[b]+=1
    return d

def bpath(n, E, mask, src, dst):
    m=len(E); badj={}
    for i,(a,b) in enumerate(E):
        if not (mask>>i)&1:
            badj.setdefault(a,set()).add((b,i)); badj.setdefault(b,set()).add((a,i))
    par={src:None}; q=deque([src])
    while q:
        x=q.popleft()
        for (y,i) in badj.get(x,()):
            if y not in par:
                par[y]=(x,i); q.append(y)
    if dst not in par: return None
    path=[]; cur=dst
    while par[cur] is not None:
        x,i=par[cur]; path.append(i); cur=x
    return path[::-1]

def absorb(n, E, mask, path, U, W):
    newmask=mask
    for i in path:
        la=labels_of(n,E,newmask)
        if la[U]==la[W]: break
        la=labels_of(n,E,newmask|(1<<i))
        if la is not None:
            newmask|=(1<<i)
    return newmask

def main():
    rng=Rng(20261101)
    out=dict(filtered=dict(pos=0,coll=0,negmiss=0),choice=dict(pos=0,coll=0,negmiss=0))
    for n in (4,5,6,7,8):
        for D in (5,6,7):
            m0=2*n-D
            if m0<2: continue
            for rep in range(25):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m0)]
                d=degrees(n,E)
                if any(a==b for (a,b) in E) or d[0]!=1: continue
                nb=[b if a==0 else a for (a,b) in E if a==0 or b==0][0]
                if nb in (1,2):     # leaf edge is terminal-terminal: skip (filtered)
                    continue
                n2,E2,rm=delv(n,E,0)
                U,W,P=rm[2],rm[1],rm[nb]
                m=len(E2); full=(1<<m)-1
                imgs={}; pos=0; coll=0; negmiss=0
                imgs2={}
                for mask in range(1<<m):
                    la=labels_of(n2,E2,mask)
                    if la is None: continue
                    lb=labels_of(n2,E2,full^mask)
                    if lb is None: continue
                    if la[U]!=la[W] and lb[P]==lb[U]==lb[W]:
                        pos+=1
                        pU=bpath(n2,E2,mask,U,W)
                        pW=bpath(n2,E2,mask,W,U)
                        nm=absorb(n2,E2,mask,pU,U,W)
                        la2=labels_of(n2,E2,nm); lb2=labels_of(n2,E2,full^nm)
                        ineg=la2[U]==la2[W] and (la2[P]!=la2[U] or not(lb2[P]==lb2[U]==lb2[W]))
                        if not ineg: negmiss+=1; continue
                        if nm in imgs: coll+=1
                        else: imgs[nm]=1
                        # choice variant: shorter absorbed set wins; tie -> U direction
                        nmU=nm
                        nmW=absorb(n2,E2,mask,pW,U,W)
                        sU=bin(nmU^mask).count('1'); sW=bin(nmW^mask).count('1')
                        pick=nmU if sU<=sW else nmW
                        if pick in imgs2: out['choice']['coll']+=1
                        else: imgs2[pick]=1
                out['filtered']['pos']+=pos; out['filtered']['coll']+=coll
                out['filtered']['negmiss']+=negmiss
                out['choice']['pos']+=pos
    print(out)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
