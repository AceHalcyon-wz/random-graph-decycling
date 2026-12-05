# -*- coding: utf-8 -*-
# r1592h_roundtrip.py : roundtrip test of the inverse-greedy recovery.
# Forward psi: minimal greedy absorption of the u-w B-path (from U or W,
# fewer absorbed edges wins, tie->U). Inverse candidate: walk the u-w path
# in A' from U (or W, matching), UN-absorb greedily (move A'->B' while B'
# stays acyclic and u,w still connected -> stop when disconnected).
# Test: source == psi(source) -> inverse -> source?  Also try symmetric
# un-absorb rule. Simple graphs only. Deterministic xorshift; JSON stdout.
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

def path_in(n, E, mask, side, src, dst):
    """unique src-dst path using edges IN (side==1 -> mask) or NOT in mask."""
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

def fwd(n,E,mask,U,W):
    pU=path_in(n,E,mask,0,U,W)      # B side: bits NOT set
    pW=path_in(n,E,mask,0,W,U)
    def absorb(path):
        nm=mask
        for i in path:
            la=labels_of(n,E,nm)
            if la[U]==la[W]: break
            if labels_of(n,E,nm|(1<<i)) is not None:
                nm|= (1<<i)
        return nm
    nmU=absorb(pU); nmW=absorb(pW)
    sU=bin(nmU^mask).count('1'); sW=bin(nmW^mask).count('1')
    return (nmU if sU<=sW else nmW)

def bwd(n,E,mask2,U,W,src):
    """un-absorb along the u-w path in A' from src until u,w disconnected."""
    m=len(E); nm=mask2
    p=path_in(n,E,nm,1,src,U+W-src)   # path in A' (mask side)
    for i in p:
        la=labels_of(n,E,nm)
        if la[U]!=la[W]: break          # already disconnected: stop
        if labels_of(n,E,nm&~(1<<i)) is not None:   # removing keeps A forest
            nm&= ~(1<<i)
    return nm

def main():
    rng=Rng(20261104)
    out=dict(pos=0,fwd_ok=0,round_U=0,round_W=0,round_best=0,none=0)
    for n in (4,5,6,7,8):
        for D in (4,5,6,7):
            m0=2*n-D
            if m0<2: continue
            for rep in range(18):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m0)]
                if len(set(E))!=len(E): continue
                d=degrees(n,E)
                if d[0]!=1: continue
                nb=[b if a==0 else a for (a,b) in E if a==0 or b==0][0]
                if nb in (1,2): continue
                n2,E2,rm=delv(n,E,0)
                U,W,P=rm[2],rm[1],rm[nb]
                m=len(E2); full=(1<<m)-1
                for mask in range(1<<m):
                    la=labels_of(n2,E2,mask)
                    if la is None: continue
                    lb=labels_of(n2,E2,full^mask)
                    if lb is None: continue
                    if la[U]!=la[W] and lb[P]==lb[U]==lb[W]:
                        out['pos']+=1
                        nm=fwd(n2,E2,mask,U,W)
                        bU=bwd(n2,E2,nm,U,W,U)
                        bW=bwd(n2,E2,nm,U,W,W)
                        if bU==mask: out['round_U']+=1
                        if bW==mask: out['round_W']+=1
                        if bU==mask or bW==mask: out['round_best']+=1
    print(out)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
