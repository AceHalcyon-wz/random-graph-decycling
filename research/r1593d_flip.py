# -*- coding: utf-8 -*-
# r1593d_flip.py : single-edge-flip matching test for (CS) via the ordered
# colouring counts: L = colourings of type (S,I) [eta=+1]; R = colourings of
# eta=-1; adjacency = one valid flip (move a single edge A<->B keeping both
# forests). Check perfect matching of L (Kuhn). If Hall holds on data, a
# flip-injection is the new proof candidate. n=4..6, levels 4..7.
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

def kuhn(adj, nL):
    matchR={}
    def try_k(u, vis):
        for v in adj[u]:
            if v in vis: continue
            vis.add(v)
            if v not in matchR or try_k(matchR[v], vis):
                matchR[v]=u; return True
        return False
    sz=0
    for u in range(nL):
        if try_k(u,set()): sz+=1
    return sz

def test_graph(n,E):
    m=len(E); full=(1<<m)-1
    L=[]; R=[]; typ={}
    for mask in range(1<<m):
        la=labels_of(n,E,mask)
        if la is None: continue
        lb=labels_of(n,E,full^mask)
        if lb is None: continue
        s=SGN6.get((t3(la),t3(lb)),0)
        typ[mask]=s
        if s==1: L.append(mask)
        elif s==-1: R.append(mask)
    idxR={v:i for i,v in enumerate(R)}
    adj=[]
    for mask in L:
        nb=[]
        for i in range(m):
            nm = mask ^ (1<<i)     # flip edge i across colours
            if nm in idxR:
                nb.append(idxR[nm])
        adj.append(nb)
    sz=kuhn(adj,len(L))
    return len(L),len(R),sz

def main():
    rng=Rng(20261108)
    out=dict(graphs=0,hall_fail=0,deficit=0,Ltot=0,matched=0)
    for n in (4,5,6):
        for D in (4,5,6,7):
            m=2*n-D
            if m<1 or m>n*(n-1)//2: continue
            for rep in range(25):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                L,R,sz=test_graph(n,E)
                out['graphs']+=1; out['Ltot']+=L; out['matched']+=sz
                if sz<L:
                    out['hall_fail']+=1; out['deficit']+=L-sz
                    if out['hall_fail']<=5: print('HALLFAIL',n,D,E,'L',L,'R',R,'match',sz)
    print(out)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
