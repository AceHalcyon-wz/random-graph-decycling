# -*- coding: utf-8 -*-
# r1592a_leafD5.py : GAP-61 candidates on six-term S (xchecked convention in
# r1591b vs project solver r1490e2, 120/120).
#  A: terminal-leaf three-piece identity S(G)=N2-N1-N3 at ANY level (derivation
#     check), plus the (CS)-content inequality N2 <= N1+N3.
#  B: terminal degree-2 reduction: exact linear fit of S(U) in terms of
#     S(U-t), S((U-t)+xy) and typed bucket counts of U-t.
# Deterministic xorshift; JSON on stdout.
import itertools, json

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
    """N1,N2,N3 on G'=G-leaf per the derivation; leaf has degree 1."""
    d=degrees(n,edges); assert d[leaf]==1
    nb=None
    for (a,b) in edges:
        if a==leaf: nb=b
        elif b==leaf: nb=a
    n2,E2,remap=delv(n,edges,leaf)
    p=remap[nb]
    if leaf==2: U,W=remap[0],remap[1]
    elif leaf==1: U,W=remap[0],remap[2]
    else: U,W=remap[2],remap[1]
    m2=len(E2); N1=N2=N3=0; nc=0
    for mask in range(1<<m2):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,((1<<m2)-1)^mask)
        if lb is None: continue
        nc+=1
        if la[p]==la[W] and la[p]!=la[U]: N1+=1
        if la[U]!=la[W] and lb[p]==lb[U] and lb[p]==lb[W]: N2+=1
        if la[U]==la[W] and lb[p]==lb[U] and lb[p]!=lb[W]: N3+=1
    return N1,N2,N3,nc

def main():
    rng=Rng(20261028)
    outA=dict(tests=0,idfail=0,ineq_fail=0,margin_min=None)
    for leaf in (0,1,2):
        for n in (4,5,6,7,8):
            for D in (5,6,7):     # level >=5 graphs only (level 4 already closed)
                m=2*n-D
                if m<1: continue
                for rep in range(14):
                    pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                    E=[rng.choice(pool) for _ in range(m)]
                    d=degrees(n,E)
                    if d[leaf]!=1 or any(a==b for (a,b) in E): continue
                    S=S6(n,E)
                    N1,N2,N3,nc=leaf_pieces(n,E,leaf)
                    outA['tests']+=1
                    if S!=N2-N1-N3:
                        outA['idfail']+=1
                        if outA['idfail']<=3: print('IDFAIL',n,leaf,E,S,N1,N2,N3)
                    if N2>N1+N3:
                        outA['ineq_fail']+=1
                        if outA['ineq_fail']<=5: print('INEQFAIL',n,leaf,E,S,N1,N2,N3)
                    mg=(N1+N3)-N2
                    if outA['margin_min'] is None or mg<outA['margin_min']:
                        outA['margin_min']=mg
    print('A:',outA)

    # B: terminal deg-2 exact fit  S(U) = a*S(U') + b*S(W) + (typed counts?)
    # first try the two-term fit per-sample and look at ratios.
    outB=dict(tests=0,fits={})
    rows=[]
    for n in (5,6,7,8):
        for D in (4,5,6):
            m=2*n-D
            if m<2: continue
            for rep in range(30):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                d=degrees(n,E)
                if any(a==b for (a,b) in E): continue
                for t in (0,1,2):
                    if d[t]!=2: continue
                    nb=[b if a==t else a for (a,b) in E if a==t or b==t]
                    x,y=nb
                    if x==y: continue
                    SU=S6(n,E)
                    n2,E2,rm=delv(n,E,t)
                    Sp=S6(n2,E2)
                    W=E2+[(min(rm[x],rm[y]),max(rm[x],rm[y]))]
                    SW=S6(n2,W)
                    rows.append((n,D,t,E,SU,Sp,SW))
                    outB['tests']+=1
    # per-row: SU = a*Sp + b*SW? solve on rows where (Sp,SW) independent
    import collections
    pat=collections.Counter()
    for (n,D,t,E,SU,Sp,SW) in rows:
        # try small integer combos
        found=None
        for a in range(-3,4):
            for b in range(-3,4):
                if SU==a*Sp+b*SW:
                    found=(a,b); break
            if found: break
        pat[found]+=1
    outB['fit_patterns']=dict(pat)
    print('B:',outB['tests'],'fit patterns:',dict(pat))
    print('JSON_BEGIN')
    print(json.dumps(dict(A=outA,B=outB),ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
