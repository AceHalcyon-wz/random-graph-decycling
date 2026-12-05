# -*- coding: utf-8 -*-
# r1591c_peredge.py : GAP-61 per-edge universal tests (six-term S, xchecked vs
# r1490e2 solver in r1591b):
#   H1: every non-edge with exactly one terminal endpoint satisfies S(U+e)>=S(U)
#   H2: every non-edge incident to a terminal (incl. TT) satisfies S(U+e)>=S(U)
#   H3: every non-edge whose endpoints have no common neighbour satisfies S>=climb
#   H4 (control): every NN non-edge  -- expected false
# Domains: simple+multi n=4..9, levels D=4..8; adversarial dense/theta families.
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

def test_graph(n,E,stats,limit_log):
    S=S6(n,E)
    eset=set(E)
    ne=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in eset]
    nbr=[set() for _ in range(n)]
    for (x,y) in E: nbr[x].add(y); nbr[y].add(x)
    for e in ne:
        S2=S6(n,E+[e])
        d=S2-S
        for key,cond in (('H1',(e[0]<3)!=(e[1]<3)),
                         ('H2',e[0]<3 or e[1]<3),
                         ('H3',not (nbr[e[0]]&nbr[e[1]])),
                         ('H4',e[0]>=3 and e[1]>=3)):
            if cond:
                stats[key]['n']+=1
                if d<0:
                    stats[key]['viol']+=1
                    if len(limit_log[key])<5: limit_log[key].append((n,E,e,S,S2))

def main():
    rng=Rng(20261025)
    stats={k:dict(n=0,viol=0) for k in ('H1','H2','H3','H4')}
    log_v={k:[] for k in stats}
    graphs=0
    for n in (4,5,6,7,8,9):
        for D in (4,5,6,7,8):
            m=2*n-D
            if m<0 or m>n*(n-1)//2: continue
            for rep in range(14):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                test_graph(n,E,stats,log_v); graphs+=1
    # adversarial families: dense (few non-edges), theta-like, paths of triangles
    adv=[]
    n=5; adv.append((n,[(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]))       # K_{2,3} core (level 4)
    n=6; adv.append((n,[(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3)]))
    n=7; adv.append((n,[(0,3),(0,4),(1,4),(1,5),(2,5),(2,6),(3,6)])) # 7-cycle-like with terminals
    n=8; adv.append((n,[(0,3),(3,4),(4,1),(1,5),(5,2),(2,6),(6,7),(7,0)])) # cycle 0-3-4-1-5-2-6-7-0
    for n,E in adv:
        if not any(a==b for (a,b) in E): test_graph(n,E,stats,log_v); graphs+=1
    # dense graphs: all edges except a few (terminals adjacent to almost everything)
    for n in (5,6,7):
        pool=[(i,j) for i in range(n) for j in range(i+1,n)]
        keep=len(pool)-rng.below(3)-1
        E=[pool[rng.below(len(pool))] for _ in range(keep)]
        E=sorted(set(E))
        if len(E)<2*n-8: continue
        test_graph(n,E,stats,log_v); graphs+=1
    out=dict(graphs=graphs,stats=stats,violations={k:v for k,v in log_v.items()})
    print('graphs',graphs)
    for k in stats: print(k,stats[k])
    for k,v in log_v.items():
        for rec in v: print('VIOL',k,rec)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
