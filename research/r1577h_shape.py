
# -*- coding: utf-8 -*-
# r1577h_shape.py : shape of S(x,y) for all m; test leaf law S(G)=((x+y)/(xy)) S(G-e)
import itertools, random
import sympy as sp

def labels(n,edges,mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return lab

TOP=(0,0,0); T1=(0,0,1); T2=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
def tpart(lab):
    a,b,c=lab[0],lab[1],lab[2]
    if a==b==c: return TOP
    if a==b: return T1
    if a==c: return T2
    if b==c: return PA
    return BOT
SGN={(BOT,TOP):1,(PA,T1):-1,(PA,T2):-1,(T1,T2):-1}

x,y=sp.symbols('x y')
def Ssym(n,edges):
    m=len(edges); S={}
    for mask in range(1<<m):
        la=labels(n,edges,mask)
        if la is None: continue
        lb=labels(n,edges,(1<<m)-1-mask)
        if lb is None: continue
        s=SGN.get((tpart(la),tpart(lb)),0)
        if s==0: continue
        key=(len(set(la)),len(set(lb)))
        S[key]=S.get(key,0)+s
    expr=sp.expand(sum(c*x**a*y**b for (a,b),c in S.items() if c))
    return S, expr

print('=== shape of S for n=5, all m (one graph each, plus factor) ===')
n=5
allE=[(i,j) for i in range(n) for j in range(i+1,n)]
rng=random.Random(5)
for m in range(3,10):
    for trial in range(3):
        E=sorted(rng.sample(allE,m))
        S,expr=Ssym(n,E)
        if expr!=0:
            print('m=%d 2n-m=%d S=%s  factor=%s'%(m,2*n-m,expr,sp.factor(expr)))
            break
    else:
        print('m=%d all three graphs gave S=0'%m)

print()
print('=== leaf law test: non-terminal leaf z (degree 1), edge e=zw ===')
def test_leaf(n, edges, z, w):
    e=(z,w)
    idx=[i for i,ee in enumerate(edges) if (ee[0]==z and ee[1]==w) or (ee[0]==w and ee[1]==z)]
    assert len(idx)==1, idx
    e2=edges[idx[0]]
    rest=[ee for i,ee in enumerate(edges) if i!=idx[0]]
    S1,e1=Ssym(n,edges)
    S2,e2v=Ssym(n,rest)
    lhs=sp.expand(e1)
    rhs=sp.expand(((x+y)/(x*y))*e2v)
    return sp.simplify(lhs-rhs)==0, e1, e2v

cases=[
 (6,[(5,0),(5,1),(5,2),(0,3),(1,4),(2,4),(3,4)],5,0),   # z=5 leaf to terminal 0
 (6,[(5,0),(5,1),(5,2),(0,3),(1,3),(2,4),(3,4),(3,5)],5,0),  # z=5: edges to 0 and 3 -> not a leaf, skip
 (7,[(6,3),(0,1),(1,2),(0,2),(0,3),(1,4),(2,5),(3,4),(4,5)],6,3),  # z=6 nonterminal leaf on 3
 (7,[(6,0),(0,1),(1,2),(0,2),(0,3),(1,4),(2,5),(3,4),(4,5)],6,0),  # z=6 nonterminal leaf on terminal 0
]
for n,E,z,w in cases:
    ok,e1,e2v=test_leaf(n,E,z,w)
    print('n=%d z=%d w=%d leaf law ok=%s'%(n,z,w,ok))
    if not ok: print('   S(G)=',e1,'  S(G-e)=',e2v)
