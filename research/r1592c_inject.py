# -*- coding: utf-8 -*-
# r1592c_inject.py : injection test for the leaf (CS)-content inequality.
# Domain  pos = {(A,B) DF of G' : u,w sep in A, p,u,w same B-component}
# Target  neg = {(A,B) DF of G' : u,w together in A and (p not in u's A-comp
#                                    or not(p,u,w same B-component))}
# Switch: greedy absorption of the u-w B-path into A (canonical subset S;
# from u end or from w end, both variants measured), mapping pos -> togA
# colourings; measure collision rate and neg-membership of images.
# Deterministic xorshift; JSON on stdout.
import json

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

def switch(n, E, mask, src, dst):
    """greedy absorb the src->dst B-path into A; returns new mask or None."""
    m=len(E)
    badj={}
    full=(1<<m)-1
    for i,(a,b) in enumerate(E):
        if not (mask>>i)&1:
            badj.setdefault(a,set()).add((b,i)); badj.setdefault(b,set()).add((a,i))
    from collections import deque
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
    path.reverse()
    newmask=mask
    for i in path:
        la=labels_of(n,E,newmask|(1<<i))
        if la is not None:
            newmask|= (1<<i)
    return newmask

def main():
    rng=Rng(20261030)
    out=dict(graphs=0,pos=0,inj_fail=0,neg_fail=0,coll=0)
    # dst is the opposite terminal; run both variants
    for variant in ('U->W','W->U'):
        o=dict(graphs=0,pos=0,coll=0,negmiss=0)
        for n in (4,5,6,7,8):
            for D in (5,6,7):
                m0=2*n-D
                if m0<2: continue
                for rep in range(20):
                    pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                    E=[rng.choice(pool) for _ in range(m0)]
                    d=degrees(n,E)
                    if any(a==b for (a,b) in E): continue
                    if d[0]!=1: continue    # leaf at terminal g=0
                    nb=[b if a==0 else a for (a,b) in E if a==0 or b==0][0]
                    n2,E2,rm=delv(n,E,0)
                    U,W,P=rm[2],rm[1],rm[nb]
                    m=len(E2); full=(1<<m)-1
                    images={}
                    for mask in range(1<<m):
                        la=labels_of(n2,E2,mask)
                        if la is None: continue
                        lb=labels_of(n2,E2,full^mask)
                        if lb is None: continue
                        sepA = la[U]!=la[W]
                        pbboth = lb[P]==lb[U]==lb[W]
                        if sepA and pbboth:
                            o['pos']+=1; out['pos']+=1
                            src,dst=(U,W) if variant=='U->W' else (W,U)
                            nm=switch(n2,E2,mask,src,dst)
                            if nm is None:
                                o['negmiss']+=1; continue
                            # check image is togA and in neg set
                            la2=labels_of(n2,E2,nm); lb2=labels_of(n2,E2,full^nm)
                            tog = la2[U]==la2[W]
                            ineg = tog and (la2[P]!=la2[U] or not (lb2[P]==lb2[U]==lb2[W]))
                            if not ineg: o['negmiss']+=1
                            key=nm
                            if key in images:
                                o['coll']+=1; out['coll']+=1
                            else:
                                images[key]=1
                    if o['pos']>0: o['graphs']+=1
        out[variant]=o
        print(variant,o)
    print('total',out['graphs'],out['pos'],out['coll'])
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
