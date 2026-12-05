# -*- coding: utf-8 -*-
# r1592d_coll.py : diagnose collision pairs of the greedy absorption switch
# (pos -> neg), and test repaired variants:
#   V1 minimal prefix (stop at first u-w connection)
#   V2 maximal (previous behaviour)
#   V3 per-colouring choice min(|S|) among {V1 from U, V1 from W}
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

def absorb(n, E, mask, path, U, W, stop_at_conn):
    newmask=mask
    for i in path:
        if stop_at_conn:
            la=labels_of(n,E,newmask)
            if la[U]==la[W]: break
        la=labels_of(n,E,newmask|(1<<i))
        if la is not None:
            newmask|=(1<<i)
    return newmask

def run_variant(n2,E2,U,W,P,stop_at_conn,src):
    m=len(E2); full=(1<<m)-1
    imgs={}; pos=0; coll=0; negmiss=0; pairs=[]
    for mask in range(1<<m):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,full^mask)
        if lb is None: continue
        if la[U]!=la[W] and lb[P]==lb[U]==lb[W]:
            pos+=1
            path=bpath(n2,E2,mask,src,U+W-src)
            if path is None:
                negmiss+=1; continue
            nm=absorb(n2,E2,mask,path,U,W,stop_at_conn)
            la2=labels_of(n2,E2,nm); lb2=labels_of(n2,E2,full^nm)
            tog=la2[U]==la2[W]
            ineg=tog and (la2[P]!=la2[U] or not(lb2[P]==lb2[U]==lb2[W]))
            if not ineg: negmiss+=1; continue
            if nm in imgs:
                coll+=1
                if len(pairs)<4: pairs.append((imgs[nm],mask,nm))
            else:
                imgs[nm]=mask
    return dict(pos=pos,coll=coll,negmiss=negmiss,pairs=pairs)

def main():
    rng=Rng(20261031)
    out={k:dict(pos=0,coll=0,negmiss=0) for k in
         ('V1_maxU','V1_maxW','V2_minU','V2_minW')}
    examples=[]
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
                n2,E2,rm=delv(n,E,0)
                U,W,P=rm[2],rm[1],rm[nb]
                for key,(stop,src) in (('V1_maxU',(False,U)),('V1_maxW',(False,W)),
                                        ('V2_minU',(True,U)),('V2_minW',(True,W))):
                    r=run_variant(n2,E2,U,W,P,stop,src)
                    for kk in ('pos','coll','negmiss'): out[key][kk]+=r[kk]
                    if r['pairs'] and len(examples)<3:
                        examples.append((key,n2,E2,U,W,P,r['pairs'][0]))
    for k in out: print(k,out[k])
    for ex in examples: print('EX',ex)
    print('JSON_BEGIN')
    print(json.dumps(dict(stats=out,examples=str(examples)[:2000]),ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
