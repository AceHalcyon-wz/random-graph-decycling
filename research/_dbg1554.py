# -*- coding: utf-8 -*-
import os, importlib.util
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
E=[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]
n=6
N,X,R=rr.N_X_R(n,E,T4)
print('N',[int(x) for x in rr.trim(N)])
print('X',[int(x) for x in rr.trim(X)])
print('R',[int(x) for x in rr.trim(R)])
print('[t^{2n-4}]R =', (rr.trim(R)[2*n-4] if len(rr.trim(R))>2*n-4 else 0))
# direct forest count check
def forests(n,E):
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
        if ok: out.append(mask)
    return out
def po(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    lab={}; out=[]
    for i in range(n):
        r=f(i)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)
D1=(0,1,0,1); D2=(0,1,1,0)
p=q=x=b=tau=0
for mask in forests(n,E):
    deg=bin(mask).count('1'); pi=po(n,E,mask)
    if deg==n-1: tau+=1
    if deg==n-2:
        if pi[0]!=pi[1]: p+=1
        if pi[2]!=pi[3]: q+=1
        if pi[0]!=pi[1] and pi[2]!=pi[3]:
            if pi==D1: x+=1
            elif pi==D2: x-=1
    if deg==n-3:
        if pi[0]!=pi[1] and pi[2]!=pi[3] and pi!=D1 and pi!=D2: b+=1
print('direct counts: p q x tau b =',p,q,x,tau,b,'pq-x^2',p*q-x*x,'tau*b',tau*b)

