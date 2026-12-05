
# -*- coding: utf-8 -*-
# r1578b_leaf_full.py : verify leaf law for the FULL S(x,y) (including cyclic colorings)
# S(G) = ((x+y)/(xy)) * S(G-e) for a NON-TERMINAL leaf z with edge e=z w
import random
import sympy as sp

def lab_beta(n,edges,mask):
    par=list(range(n)); beta=0
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: beta+=1; continue
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return lab,beta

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
def Sfull(n,edges):
    m=len(edges); full=(1<<m)-1; acc={}
    for mask in range(1<<m):
        la,ba=lab_beta(n,edges,mask)
        lb,bb=lab_beta(n,edges,full-mask)
        s=SGN.get((tpart(la),tpart(lb)),0)
        if s==0: continue
        key=(len(set(la)),len(set(lb)))
        acc[key]=acc.get(key,0)+s
    return sp.expand(sum(c*x**a*y**b for (a,b),c in acc.items() if c))

def deg_z(edges,z):
    return sum(1 for (u,v) in edges if u==z or v==z)

rng=random.Random(777)
def rand_with_leaf(n,m,z,w):
    # build random graph on n vertices, force z to be a leaf attached to w
    others=[v for v in range(n) if v!=z]
    allE=[(i,j) for i in range(n) for j in range(i+1,n) if z not in (i,j)]
    E=[tuple(sorted((z,w)))]+sorted(rng.sample(allE,m-1))
    return sorted(set(E))

print('=== full-S leaf law test ===')
cases=[]
# handcrafted + random, with terminals 0,1,2 and nonterminal leaves
cases.append((6,[(5,3),(0,1),(1,2),(0,2),(0,3),(1,4),(2,4),(3,4)],5,3))
cases.append((6,[(5,0),(0,1),(1,2),(0,2),(0,3),(1,4),(2,4),(3,4)],5,0))
cases.append((7,[(6,3),(0,1),(1,2),(0,2),(0,3),(1,4),(2,5),(3,4),(4,5)],6,3))
for t in range(6):
    n=rng.choice([6,7]); m=rng.choice([n-1,n,2*n-4,2*n-5])
    z=n-1; w=rng.randrange(n-1)
    cases.append((n,rand_with_leaf(n,m,z,w),z,w))
ok=0; bad=0
for n,E,z,w in cases:
    if deg_z(E,z)!=1:
        print('  skip (z degree %d):'%deg_z(E,z)); continue
    e=[ee for ee in E if z in ee][0]
    rest=[ee for ee in E if z not in ee]
    A=Sfull(n,E); B=Sfull(n,rest)
    diff=sp.simplify(sp.expand(A-((x+y)/(x*y))*B))
    good=(diff==0)
    if good: ok+=1
    else:
        bad+=1
        print('  FAIL n=%d z=%d w=%d'%(n,z,w))
        print('    E=',E)
        print('    S(G)=',A)
        print('    S(G-e)=',B)
print('leaf-law: ok=%d bad=%d'%(ok,bad))

print()
print('=== degree-2 non-terminal vertex: look for a recursion for full S ===')
def rand_with_deg2(n,m,z,x1,x2):
    allE=[(i,j) for i in range(n) for j in range(i+1,n) if z not in (i,j)]
    E=[tuple(sorted((z,x1))),tuple(sorted((z,x2)))]
    rest=[ee for ee in allE if ee not in [tuple(sorted((z,x1))),tuple(sorted((z,x2)))]]
    E+=sorted(rng.sample(rest,m-2))
    return sorted(set(E))
for t in range(4):
    n=rng.choice([6,7]); m=rng.choice([2*n-4,2*n-5])
    z=n-1; x1,x2=rng.sample(range(n-1),2)
    E=rand_with_deg2(n,m,z,x1,x2)
    dz=deg_z(E,z)
    if dz!=2: 
        print('  skip deg',dz); continue
    A=Sfull(n,E)
    # variants: G-z ; G-z + edge x1x2 ; G-z with x1,x2 identified (no edge)
    sub=[ee for ee in E if z not in ee]
    A1=Sfull(n,sub)                       # n vertices, z isolated
    E2=sorted(sub+[tuple(sorted((x1,x2)))])
    A2=Sfull(n,E2)                        # n vertices, z isolated, plus chord
    print('deg2 case n=%d m=%d z=%d x1=%d x2=%d'%(n,m,z,x1,x2))
    print('   S(G)=',A)
    print('   S(G-z)=',A1,'  S(G-z+x1x2)=',A2)
    print('   try  (1/x+1/y)*... combos: A - ((1/x+1/y)^2? )')
