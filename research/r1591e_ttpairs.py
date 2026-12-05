# -*- coding: utf-8 -*-
# r1591e_ttpairs.py : per-edge TT climb claims by pair type (ga / gb / ab),
# six-term S, on n=4..8, D=4..8, simple+multi. Also per-edge re-test of
# "non-edge incident to terminal 0 (=g)" separately for g/a/b.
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

def main():
    rng=Rng(20261027)
    stats={k:dict(n=0,viol=0) for k in ('TT_ga','TT_gb','TT_ab','T0_any','T1_any','T2_any')}
    viols={k:[] for k in stats}
    graphs=0
    for n in (4,5,6,7,8):
        for D in (4,5,6,7,8):
            m=2*n-D
            if m<0 or m>n*(n-1)//2: continue
            for rep in range(12):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                graphs+=1
                S=S6(n,E)
                eset=set(E)
                ne=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in eset]
                for e in ne:
                    S2=S6(n,E+[e]); d=S2-S
                    i,j=e
                    if i<3 and j<3:
                        pr=tuple(sorted((i,j)))
                        key={(0,1):'TT_ga',(0,2):'TT_gb',(1,2):'TT_ab'}[pr]
                        stats[key]['n']+=1
                        if d<0 and len(viols[key])<4: viols[key].append((n,E,e,S,S2))
                        if d<0: stats[key]['viol']+=1
                    for t,kk in ((0,'T0_any'),(1,'T1_any'),(2,'T2_any')):
                        if i==t or j==t:
                            stats[kk]['n']+=1
                            if d<0:
                                stats[kk]['viol']+=1
                                if len(viols[kk])<4: viols[kk].append((n,E,e,S,S2))
    out=dict(graphs=graphs,stats=stats,viols=viols)
    print('graphs',graphs)
    for k in stats: print(k,stats[k])
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
