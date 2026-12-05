
# -*- coding: utf-8 -*-
# r1577d_Tpoly.py: is T(z)=sum_A sgn z^{cA+cB} identically zero when m=2n-4 ?
import itertools, random, json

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

def Tpoly(n,edges):
    m=len(edges); T={}
    for mask in range(1<<m):
        la=labels(n,edges,mask)
        if la is None: continue
        lb=labels(n,edges,(1<<m)-1-mask)
        if lb is None: continue
        s=SGN.get((tpart(la),tpart(lb)),0)
        if s==0: continue
        d=len(set(la))+len(set(lb))
        T[d]=T.get(d,0)+s
    return T

def run(n,m,count,seed,label):
    rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    nz=0; zero=0; samples=[]
    for _ in range(count):
        E=sorted(rng.sample(allE,m)) if m<=len(allE) else None
        if E is None: continue
        T=Tpoly(n,E)
        Tnz={k:v for k,v in T.items() if v!=0}
        if Tnz: 
            nz+=1
            if len(samples)<3: samples.append((E,Tnz))
        else: zero+=1
    print('%s n=%d m=%d : identically-zero=%d, nonzero=%d, samples=%s'%(label,n,m,zero,nz,samples[:2]))

# exact m = 2n-4
run(5,6,40,1,'2n-4')
run(6,8,40,2,'2n-4')
run(7,10,25,3,'2n-4')
# off-boundary for comparison
run(5,5,40,4,'2n-5')
run(5,7,40,5,'2n-3')
run(6,9,25,6,'2n-3')
run(6,7,40,7,'2n-5')
