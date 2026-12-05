# -*- coding: utf-8 -*-
# r1592f_stress.py : hard stress test of the "minimal-absorption choice"
# injection pos -> neg (role g leaf case) on the (CS)-relevant domain
# (leaf neighbour non-terminal). Corpora: random multigraphs n=4..9 D=4..8,
# theta/dense/triangle-chain adversarial families. Records collisions and
# neg-misses. Deterministic xorshift; JSON on stdout.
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

def inj_test(n2,E2,U,W,P,log):
    m=len(E2); full=(1<<m)-1
    imgs={}; pos=0; coll=0; negmiss=0
    for mask in range(1<<m):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,full^mask)
        if lb is None: continue
        if la[U]!=la[W] and lb[P]==lb[U]==lb[W]:
            pos+=1
            pU=bpath(n2,E2,mask,U,W); pW=bpath(n2,E2,mask,W,U)
            nmU=absorb(n2,E2,mask,pU,U,W)
            nmW=absorb(n2,E2,mask,pW,U,W)
            sU=bin(nmU^mask).count('1'); sW=bin(nmW^mask).count('1')
            nm=nmU if sU<=sW else nmW
            la2=labels_of(n2,E2,nm); lb2=labels_of(n2,E2,full^nm)
            ineg=la2[U]==la2[W] and (la2[P]!=la2[U] or not(lb2[P]==lb2[U]==lb2[W]))
            if not ineg:
                negmiss+=1
                if log is not None and log['negmiss']<5:
                    log['neg_examples'].append((n2,E2,U,W,P,mask,nm))
                continue
            if nm in imgs:
                coll+=1
                if log is not None and log['coll']<5:
                    log['coll_examples'].append((n2,E2,U,W,P,imgs[nm],mask,nm))
            else:
                imgs[nm]=mask
    return pos,coll,negmiss

def main():
    rng=Rng(20261102)
    out=dict(graphs=0,pos=0,coll=0,negmiss=0,
             coll_examples=[],neg_examples=[])
    def run(n,E):
        d=degrees(n,E)
        if any(a==b for (a,b) in E) or d[0]!=1: return
        if len(set(E))!=len(E): return   # simple graphs only (parallel pairs reduce via S(U)=2S(U/uv))
        nb=[b if a==0 else a for (a,b) in E if a==0 or b==0][0]
        if nb in (1,2): return
        n2,E2,rm=delv(n,E,0)
        U,W,P=rm[2],rm[1],rm[nb]
        pos,coll,negmiss=inj_test(n2,E2,U,W,P,out)
        out['graphs']+=1; out['pos']+=pos; out['coll']+=coll; out['negmiss']+=negmiss
    for n in (4,5,6,7,8,9):
        for D in (4,5,6,7,8):
            m0=2*n-D
            if m0<2: continue
            for rep in range(20):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m0)]
                run(n,E)
    # adversarial: theta-like, chains, dense
    fams=[]
    fams.append((7,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,3)]))
    fams.append((8,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,7),(7,4)]))
    fams.append((6,[(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]))
    fams.append((9,[(0,3),(3,4),(4,0),(1,4),(4,5),(5,1),(2,5),(5,6),(6,2)]))
    fams.append((7,[(0,3),(1,3),(2,3),(3,4),(4,5),(5,6)]))
    for n,E in fams: run(n,E)
    # dense with leaf: all pairs + one pendant terminal
    for n in (5,6,7):
        E=[(i,j) for i in range(1,n) for j in range(i+1,n)]  # no edges at 0 except leaf
        E=E+[(0,3)]
        run(n,E)
    print(out['graphs'],out['pos'],'coll',out['coll'],'negmiss',out['negmiss'])
    for c in out['coll_examples'][:3]: print('COLL',c)
    for c in out['neg_examples'][:3]: print('NEGMISS',c)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
