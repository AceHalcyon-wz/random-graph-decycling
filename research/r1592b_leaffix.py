# -*- coding: utf-8 -*-
# r1592b_leaffix.py : corrected role-specific terminal-leaf three-piece
# identities for the SIX-term S at ANY level (derivation re-done per role):
#  leaf=b: S = N2 - N1 - N3 with  N1=#{pA has W only}, N2=#{sepA & pB has both},
#          N3=#{togA & pB has U only}
#  leaf=a: S = N2 - N1u - N1w with N1u=#{pA has U only & togB}, N1w=#{pA has W only}
#  leaf=g: S = M2 - M1 - M3 with M1=#{togA & pA misses U}, M2=#{sepA & pB has both},
#          M3=#{togA & not(pB has both)}
# Checks: identity S == pieces; (CS)-content inequality pos <= neg per role;
# level >= 5 graphs (simple+multi), all n=4..8, D=5..8. Deterministic xorshift.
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

def delv(n, edges, z):
    mp=[x for x in range(n) if x!=z]; remap={old:i for i,old in enumerate(mp)}
    return len(mp), [(min(remap[a],remap[b]),max(remap[a],remap[b]))
                     for (a,b) in edges if a!=z and b!=z], remap

def degrees(n, edges):
    d=[0]*n
    for a,b in edges: d[a]+=1; d[b]+=1
    return d

def leaf_pieces(n, edges, leaf):
    d=degrees(n,edges); assert d[leaf]==1
    nb=None
    for (a,b) in edges:
        if a==leaf: nb=b
        elif b==leaf: nb=a
    n2,E2,rm=delv(n,edges,leaf)
    p=rm[nb]
    if leaf==2: U,W=rm[0],rm[1]
    elif leaf==1: U,W=rm[0],rm[2]
    else:        U,W=rm[2],rm[1]
    m2=len(E2); N1=N1u=N1w=N2=N3=M1=M3=0
    for mask in range(1<<m2):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,((1<<m2)-1)^mask)
        if lb is None: continue
        pa_u = la[p]==la[U]; pa_w = la[p]==la[W]
        pb_u = lb[p]==lb[U]; pb_w = lb[p]==lb[W]
        sepA = la[U]!=la[W]; togA = not sepA
        togB = lb[U]==lb[W]
        if leaf==2:
            if pa_w and not pa_u: N1+=1
            if sepA and pb_u and pb_w: N2+=1
            if togA and pb_u and not pb_w: N3+=1
        elif leaf==1:
            if pa_u and not pa_w and togB: N1u+=1
            if pa_w and not pa_u: N1w+=1
            if sepA and pb_u and pb_w: N2+=1
        else:
            if togA and not pa_u: M1+=1
            if sepA and pb_u and pb_w: N2+=1
            if togA and not (pb_u and pb_w): M3+=1
    if leaf==2: return dict(pos=N2,neg=N1+N3,S=N2-N1-N3)
    if leaf==1: return dict(pos=N2,neg=N1u+N1w,S=N2-N1u-N1w)
    return dict(pos=N2,neg=M1+M3,S=N2-M1-M3)

def main():
    rng=Rng(20261029)
    out=dict(tests=0,idfail=0,ineq_fail=0,margin_min=None,byrole={})
    for leaf in (0,1,2):
        stats=dict(tests=0,idfail=0,ineq_fail=0)
        for n in (4,5,6,7,8):
            for D in (5,6,7,8):
                m=2*n-D
                if m<1: continue
                for rep in range(16):
                    pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                    E=[rng.choice(pool) for _ in range(m)]
                    d=degrees(n,E)
                    if d[leaf]!=1 or any(a==b for (a,b) in E): continue
                    S=S6(n,E)
                    r=leaf_pieces(n,E,leaf)
                    stats['tests']+=1; out['tests']+=1
                    if S!=r['S']:
                        stats['idfail']+=1; out['idfail']+=1
                        if stats['idfail']<=3:
                            print('IDFAIL',n,leaf,E,S,r)
                    if r['pos']>r['neg']:
                        stats['ineq_fail']+=1; out['ineq_fail']+=1
                        if stats['ineq_fail']<=4:
                            print('INEQFAIL',n,leaf,E,S,r)
                    mg=r['neg']-r['pos']
                    if out['margin_min'] is None or mg<out['margin_min']:
                        out['margin_min']=mg
        out['byrole'][str(leaf)]=stats
    print(out)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
