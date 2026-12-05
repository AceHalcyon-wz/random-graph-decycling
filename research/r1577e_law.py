
# -*- coding: utf-8 -*-
# r1577e_law.py : (1) support of T(z) for all m (n=5 exhaustive-ish, n=6 random)
#                 (2) divisibility of S(x,y) by (x-y) at m=2n-4  (sympy)
import itertools, random, json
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

def Spoly_Tpoly(n,edges):
    m=len(edges)
    T={}
    Sxy={}
    for mask in range(1<<m):
        la=labels(n,edges,mask)
        if la is None: continue
        lb=labels(n,edges,(1<<m)-1-mask)
        if lb is None: continue
        s=SGN.get((tpart(la),tpart(lb)),0)
        if s==0: continue
        cA=len(set(la)); cB=len(set(lb))
        T[cA+cB]=T.get(cA+cB,0)+s
        Sxy[(cA,cB)]=Sxy.get((cA,cB),0)+s
    return T,Sxy

print('=== (1) support of T(z) for n=5, all m (2 random graphs each) ===')
n=5
allE=[(i,j) for i in range(n) for j in range(i+1,n)]
rng=random.Random(11)
for m in range(3,10):
    for trial in range(2):
        E=sorted(rng.sample(allE,m))
        T,_=Spoly_Tpoly(n,E)
        nz={k:v for k,v in T.items() if v}
        expect=2*n-m
        print('n=5 m=%d 2n-m=%d support=%s'%(m,expect,nz))
print()
print('=== (2) S(x,y) divisibility by (x-y) at m=2n-4 ===')
def Ssym(n,edges):
    _,Sxy=Spoly_Tpoly(n,edges)
    x,y=sp.symbols('x y')
    expr=0
    for (a,b),c in Sxy.items():
        if c: expr+=c*x**a*y**b
    return sp.expand(expr), (x,y)

for n in [5,6]:
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=2*n-4
    rng=random.Random(77+n)
    cnt=0; div=0; exs=[]
    for _ in range(12):
        E=sorted(rng.sample(allE,m))
        expr,(x,y)=Ssym(n,E)
        q,r=sp.div(expr, x-y, x)
        ok=sp.simplify(r)==0
        cnt+=1; div+= 1 if ok else 0
        if len(exs)<3 and expr!=0:
            exs.append((E,sp.factor(expr)))
    print('n=%d m=%d : divisible-by-(x-y) %d/%d'%(n,m,div,cnt))
    for E,f in exs: print('   example factor',f)
