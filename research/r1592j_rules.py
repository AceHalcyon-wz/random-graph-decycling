# -*- coding: utf-8 -*-
# r1592j_rules.py : tie-break/variant sweep for psi on the collision core and
# the full planted corpus. Rules:
#  R0 min|S| tie->U (original)   R1 min|S| tie->W
#  R2 U-only   R3 W-only
#  R4 min|S| tie->smaller first absorbed edge index
#  R5 min|S| tie->larger  first absorbed edge index
#  R6 max|S| tie->U (maximal absorption from both ends, more edges wins)
#  R7 'prefix-from-U if last absorbed edge index smaller else from-W'
# JSON on stdout.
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

def absorb(n,E,mask,path,U,W):
    nm=mask
    for i in path:
        la=labels_of(n,E,nm)
        if la[U]==la[W]: break
        if labels_of(n,E,nm|(1<<i)) is not None:
            nm|=(1<<i)
    return nm

def variants(n,E,mask,U,W):
    pU=path_in(n,E,mask,0,U,W); pW=path_in(n,E,mask,0,W,U)
    nmU=absorb(n,E,mask,pU,U,W); nmW=absorb(n,E,mask,pW,U,W)
    sU=bin(nmU^mask).count('1'); sW=bin(nmW^mask).count('1')
    fU=(nmU^mask).bit_length() if nmU!=mask else 10**6
    fW=(nmW^mask).bit_length() if nmW!=mask else 10**6
    lU=max([i for i in range(len(E)) if (nmU^mask)>>i&1], default=-1)
    lW=max([i for i in range(len(E)) if (nmW^mask)>>i&1], default=-1)
    out={}
    out['R0']=nmU if sU<=sW else nmW
    out['R1']=nmW if sW<=sU else nmU
    out['R2']=nmU
    out['R3']=nmW
    out['R4']=nmU if sU<sW or (sU==sW and fU<=fW) else nmW
    out['R5']=nmU if sU<sW or (sU==sW and fU>=fW) else nmW
    out['R6']=nmU if sU>=sW else nmW
    out['R7']=nmU if lU<=lW else nmW
    return out

def inj_all(n2,E2,U,W,P,rules):
    m=len(E2); full=(1<<m)-1
    imgs={k:{} for k in rules}; pos=0; coll={k:0 for k in rules}; negmiss={k:0 for k in rules}
    for mask in range(1<<m):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,full^mask)
        if lb is None: continue
        if la[U]!=la[W] and lb[P]==lb[U]==lb[W]:
            pos+=1
            vs=variants(n2,E2,mask,U,W)
            for k in rules:
                nm=vs[k]
                la2=labels_of(n2,E2,nm); lb2=labels_of(n2,E2,full^nm)
                ineg=la2[U]==la2[W] and (la2[P]!=la2[U] or not(lb2[P]==lb2[U]==lb2[W]))
                if not ineg: negmiss[k]+=1; continue
                if nm in imgs[k]: coll[k]+=1
                else: imgs[k][nm]=mask
    return pos,coll,negmiss

def main():
    rng=Rng(20261105)
    rules=['R0','R1','R2','R3','R4','R5','R6','R7']
    tot=dict(pos=0,**{k:0 for k in rules})
    negmiss_tot={k:0 for k in rules}
    def run(n,E):
        if len(set(E))!=len(E): return
        d=[0]*n
        for a,b in E: d[a]+=1; d[b]+=1
        if d[0]!=1: return
        nb=[b if a==0 else a for (a,b) in E if a==0 or b==0][0]
        if nb in (1,2): return
        n2,E2,rm=delv(n,E,0)
        U,W,P=rm[2],rm[1],rm[nb]
        pos,coll,nm=inj_all(n2,E2,U,W,P,rules)
        tot['pos']+=pos
        for k in rules: tot[k]+=coll[k]; negmiss_tot[k]+=nm[k]
    # the collision core first
    run(6,[(0,4),(3,4),(2,4),(0,3),(0,4),(1,4),(1,3)])
    for n in (4,5,6,7,8,9):
        for D in (4,5,6,7,8):
            m0=2*n-D
            if m0<2 or m0>n*(n-1)//2: continue
            for rep in range(45):
                q=3+rng.below(n-3)
                rest=[(i,j) for i in range(1,n) for j in range(i+1,n)]
                E=[(0,q)]
                cand=[e for e in rest if e!=(0,q)]
                while len(E)<m0:
                    e=cand[rng.below(len(cand))]
                    if e not in E: E.append(e)
                run(n,E)
    fams=[(7,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,3)]),
          (8,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,7),(7,4)]),
          (6,[(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]),
          (9,[(0,3),(3,4),(4,0),(1,4),(4,5),(5,1),(2,5),(5,6),(6,2)]),
          (7,[(0,3),(1,3),(2,3),(3,4),(4,5),(5,6)])]
    for n,E in fams: run(n,E)
    for n in (5,6,7,8):
        run(n,[(i,j) for i in range(1,n) for j in range(i+1,n)]+[(0,3)])
    print('pos',tot['pos'])
    for k in rules: print(k,'coll',tot[k],'negmiss',negmiss_tot[k])
    print('JSON_BEGIN')
    print(json.dumps(dict(pos=tot['pos'],coll={k:tot[k] for k in rules},
                          negmiss=negmiss_tot),ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
