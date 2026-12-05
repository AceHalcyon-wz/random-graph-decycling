"""Independent brute force: enumerate all forests, classes, T = ab+ac+bc+Nc-Ne
and Delta3 = ab + c(Z-e) - Ne  (= T + c^2)."""
import itertools
from collections import defaultdict
import sys
sys.path.insert(0,'.')
from poly3_2106 import polys, classes

def brute(n, E, u, v, w):
    m = len(E)
    cls = defaultdict(lambda: defaultdict(int))
    for mask in range(1 << m):
        # acyclicity + components
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        k = bin(mask).count('1')
        cyc = False
        for i,(a,b) in enumerate(E):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb: cyc = True; break
                par[ra] = rb
        if cyc: continue
        comp = [find(x) for x in range(n)]
        same = lambda x,y: comp[x]==comp[y]
        if same(u,v) and same(v,w): X='1'
        elif same(u,v) and not same(u,w): X='uv'
        elif same(u,w) and not same(u,v): X='uw'
        elif same(v,w) and not same(u,v): X='vw'
        elif not same(u,v) and not same(u,w) and not same(v,w): X='5'
        else: X='??'
        cls[X][k] = cls[X].get(k,0)+1
    return cls

def mul(P,Q):
    R=defaultdict(int)
    for d1,c1 in P.items():
        for d2,c2 in Q.items(): R[d1+d2]+=c1*c2
    return {d:c for d,c in R.items() if c}
def add(*Ps):
    R=defaultdict(int)
    for P in Ps:
        for d,c in P.items(): R[d]+=c
    return {d:c for d,c in R.items() if c}
def sub(P,Q): return add(P,{d:-c for d,c in Q.items()})

def show(name,n,E,u,v,w):
    cl = brute(n,E,u,v,w)
    Z = add(*[cl[X] for X in ('1','uv','uw','vw','5')])
    N,E5,a,b,c = cl['1'],cl['5'],cl['uv'],cl['vw'],cl['uw']
    T   = sub(add(mul(a,b),mul(a,c),mul(b,c),mul(N,c)), mul(N,E5))
    D3  = sub(add(mul(a,b), mul(c,add(*[cl[X] for X in ('1','uv','uw','vw')]))), mul(N,E5))
    # cross-check vs DP
    f,tree = polys(n,E); c2 = classes(n,E,u,v,w,f,tree)
    same = all({d:x for d,x in c2[k].items() if x}=={d:x for d,x in cl[k].items() if x} for k in ('Z','N','a','b','c','e'))
    print(f'{name} brute==DP:{same}')
    print('   T =',dict(sorted(T.items())),' neg:',[d for d,x in T.items() if x<0])
    print('   D3=',dict(sorted(D3.items())),' neg:',[d for d,x in D3.items() if x<0])
    print('   c2=',dict(sorted(mul(c,c).items())))

C3=(3,[(0,1),(1,2),(0,2)],0,1,2)
W4=(5,[(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)],0,1,2)
Q3=(8,[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],0,1,6)
K4=(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],0,1,2)
for g in ('C3','W4','Q3','K4'):
    show(g,*eval(g))
