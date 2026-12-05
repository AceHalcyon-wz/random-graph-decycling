# -*- coding: utf-8 -*-
# test crossed identity (*) with CORRECT union-find over all vertices
import os, random
from fractions import Fraction as Q
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
def forests(n,E,w):
    m=len(E); out=[]
    for mask in range(1<<m):
        par=list(range(n)); ok=True
        for k in range(m):
            if mask>>k&1:
                a,b=E[k]
                def f(x):
                    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
                    return x
                ra,rb=f(a),f(b)
                if ra==rb: ok=False; break
                par[ra]=rb
        if ok:
            wt=Q(1)
            for k in range(m):
                if mask>>k&1: wt*=w[k]
            out.append((mask,wt))
    return out
D1=(0,1,0,1); D2=(0,1,1,0)
def part4(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    lab={}; out=[]
    for i in range(4):
        r=f(i)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)
def quants(n,E,w):
    F=forests(n,E,w); p=q=x=b=tau=Q(0)
    for mask,wt in F:
        deg=bin(mask).count('1'); pi=part4(n,E,mask)
        if deg==n-1: tau+=wt
        if deg==n-2:
            if pi[0]!=pi[1]: p+=wt
            if pi[2]!=pi[3]: q+=wt
            if pi[0]!=pi[1] and pi[2]!=pi[3]:
                if pi==D1: x+=wt
                elif pi==D2: x-=wt
        if deg==n-3:
            if pi[0]!=pi[1] and pi[2]!=pi[3] and pi!=D1 and pi!=D2: b+=wt
    return p,q,x,b,tau
def contract(n,E,e):
    x,y=e; mp={}; nxt=0
    for v in range(n):
        if v==y: continue
        mp[v]=nxt; nxt+=1
    mp[y]=mp[x]
    out=[]; wout=[]
    return nxt,mp
random.seed(11)
fails=[]; nchk=0
tests=[(5,[(0,1),(0,2),(1,3),(2,3),(3,4)]),
       (6,[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]),
       (6,[(0,1),(0,2),(0,4),(1,3),(2,3),(3,4),(4,5)]),
       (7,[(0,1),(0,2),(1,2),(2,3),(3,4),(4,5),(5,6),(0,6)])]
for n,E in tests:
    for trial in range(3):
        w=[Q(1)]*len(E) if trial==0 else [Q(random.randint(1,5),random.randint(1,3)) for _ in E]
        for k,e in enumerate(E):
            cnt=sum(1 for z in e if z<4)
            if cnt>=2: continue
            Edel=[ee for j,ee in enumerate(E) if j!=k]; wdel=[w[j] for j in range(len(E)) if j!=k]
            n2,mp=contract(n,E,e)
            Ec=[]; wc=[]
            for j,ee in enumerate(E):
                if j==k: continue
                a,b=ee
                na,nb=mp[a],mp[b]
                if na==nb: continue
                Ec.append((na,nb)); wc.append(w[j])
            p1,q1,x1,b1,tau1=quants(n,Edel,wdel)
            p2,q2,x2,b2,tau2=quants(n2,Ec,wc)
            nchk+=1
            idG_ok = (p1*q1-x1*x1==tau1*b1) and (p2*q2-x2*x2==tau2*b2)
            if p1*q2+p2*q1-2*x1*x2 != tau1*b2+tau2*b1:
                fails.append((n,E,k,idG_ok,str(p1*q2+p2*q1-2*x1*x2),str(tau1*b2+tau2*b1)))
print('checks',nchk,'crossed fails',len(fails))
for f in fails[:5]: print(f)

