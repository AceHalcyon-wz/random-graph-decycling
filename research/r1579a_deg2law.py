
# -*- coding: utf-8 -*-
# r1579a_deg2law.py : test/prove-check  S_both(G) = 2 * S_both(G-z)  at level 4 (m=2n-4), z nonterminal deg 2
import random
import sympy as sp
x,y=sp.symbols('x y')
TOP=(0,0,0); T1t=(0,0,1); T2t=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
def lab(n,edges,mask):
    par=list(range(n)); beta=0
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: beta+=1; continue
            par[ru]=rv
    mp={}; nxt=0; out=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        out[v]=mp[r]
    return out,beta
def tp(l):
    a,b,c=l[0],l[1],l[2]
    if a==b==c: return TOP
    if a==b: return T1t
    if a==c: return T2t
    if b==c: return PA
    return BOT
SGN={(BOT,TOP):1,(PA,T1t):-1,(PA,T2t):-1,(T1t,T2t):-1}
def Sboth(n,edges):
    m=len(edges); full=(1<<m)-1; acc={}
    for mask in range(1<<m):
        la,ba=lab(n,edges,mask)
        if ba: continue
        lb,bb=lab(n,edges,full-mask)
        if bb: continue
        s=SGN.get((tp(la),tp(lb)),0)
        if s==0: continue
        key=(len(set(la)),len(set(lb)))
        acc[key]=acc.get(key,0)+s
    return sp.expand(sum(c*x**a*y**b for (a,b),c in acc.items() if c)), acc

rng=random.Random(31415)
print('=== R1579-A test: S_both(G) == 2*S_both(G-z), level 4, z nonterminal degree 2 ===')
ok=0; bad=0; cases=0
for trial in range(40):
    n0=rng.choice([3,4,5,6])       # base graph on n0 vertices -> G has n=n0+1 ; need m0=2n-6=2n0-4
    m0=2*n0-4
    allE=[(i,j) for i in range(n0) for j in range(i+1,n0)]
    if m0>len(allE) or m0<2: continue
    E0=sorted(rng.sample(allE,m0))
    n=n0+1; z=n0
    x1,x2=rng.sample(range(n0),2)
    E=sorted(set(E0+[tuple(sorted((z,x1))),tuple(sorted((z,x2)))]))
    if len(E)!=2*n-4: continue
    dz=sum(1 for (u,v) in E if u==z or v==z)
    if dz!=2: continue
    cases+=1
    A,accA=Sboth(n,E)
    Esub=[(u,v) for (u,v) in E if u!=z and v!=z]
    B,accB=Sboth(n0,Esub)
    lhs=A; rhs=sp.expand(2*B)
    if sp.expand(lhs-rhs)==0: ok+=1
    else:
        bad+=1
        print(' FAIL n=%d x1=%d x2=%d E=%s'%(n,x1,x2,E))
        print('   S(G)=',lhs,'  2S(G-z)=',rhs)
    # also delta check
print('cases=%d ok=%d bad=%d'%(cases,ok,bad))

print()
print('=== extra: z adjacent to a terminal / z is cut vertex examples ===')
manual=[
 (6,[(5,0),(5,1),(0,3),(1,4),(2,3),(2,4),(3,4),(1,2)]),   # z=5 adjacent to terminals 0,1 ; m=8=2n-4
 (7,[(6,0),(6,1),(0,3),(1,4),(2,3),(2,4),(3,4),(3,5),(4,5),(0,1)]),  # m=10=2n-4
]
for n,E in manual:
    E=sorted(set(E))
    if len(E)!=2*n-4:
        print('  skip manual (m=%d need %d)'%(len(E),2*n-4)); continue
    z=n-1
    dz=sum(1 for (u,v) in E if u==z or v==z)
    A,_=Sboth(n,E)
    Esub=[(u,v) for (u,v) in E if u!=z and v!=z]
    B,_=Sboth(n-1,Esub)
    print(' n=%d m=%d dz=%d  eq=%s'%(n,len(E),dz,sp.expand(A-2*B)==0), ' S(G)=',A)

print()
print('=== level check: is the analogous law FALSE at level 5? (S_both(G) vs 2S_both(G-z)) ===')
for trial in range(6):
    n0=rng.choice([4,5]); m0=2*n0-5+2   # G has m=2n-5 -> m0 = m-2
    m0=2*(n0+1)-5-2
    allE=[(i,j) for i in range(n0) for j in range(i+1,n0)]
    if m0>len(allE) or m0<3: continue
    E0=sorted(rng.sample(allE,m0)); n=n0+1; z=n0
    x1,x2=rng.sample(range(n0),2)
    E=sorted(set(E0+[tuple(sorted((z,x1))),tuple(sorted((z,x2)))]))
    if len(E)!=2*n-5: continue
    A,_=Sboth(n,E)
    Esub=[(u,v) for (u,v) in E if u!=z and v!=z]
    B,_=Sboth(n0,Esub)
    print('  level5 n=%d m=%d eq=%s  S(G)=%s  2S(G-z)=%s'%(n,len(E),sp.expand(A-2*B)==0,A,sp.expand(2*B)))
