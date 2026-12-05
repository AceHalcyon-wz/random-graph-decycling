# -*- coding: utf-8 -*-
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1531a_Rrec as rr

def forests_enum(n, E):
    res=[]; m=len(E)
    for mask in range(1<<m):
        par=list(range(n))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        ok=True
        for i,(a,b) in enumerate(E):
            if mask>>i&1:
                ra,rb=find(a),find(b)
                if ra==rb: ok=False; break
                par[ra]=rb
        if ok: res.append([i for i in range(m) if mask>>i&1])
    return res

def Zpoly(n,E):
    z={}
    for F in forests_enum(n,E): z[len(F)]=z.get(len(F),0)+1
    L=max(z) if z else 0
    return [z.get(i,0) for i in range(L+1)]

def addp(a,b,s=1):
    L=max(len(a),len(b)); out=[0]*L
    for i in range(L): out[i]=(a[i] if i<len(a) else 0)+s*(b[i] if i<len(b) else 0)
    return out

def mulp(a,b):
    if not a or not b: return [0]
    out=[0]*(len(a)+len(b)-1)
    for i,c1 in enumerate(a):
        if c1:
            for j,c2 in enumerate(b):
                if c2: out[i+j]+=c1*c2
    return out

def contract_idx(n,E,idx):
    a,b=E[idx]
    mp={}; nxt=0
    for v in range(n):
        if v==b: continue
        mp[v]=nxt; nxt+=1
    mp[b]=mp[a]
    out=[]
    for k,(x,y) in enumerate(E):
        if k==idx: continue
        x2,y2=mp[x],mp[y]
        if x2==y2: continue
        out.append((min(x2,y2),max(x2,y2)))
    return nxt,out

def contract_e(n,E,e):
    idx=E.index(e)
    return contract_idx(n,E,idx)

def contract_both(n,E,i,j):
    n1,E1=contract_idx(n,E,i)
    a,b=E[j]
    # map
    mp={}; nxt=0
    A,B = E[i]
    for v in range(n):
        if v==B: continue
        mp[v]=nxt; nxt+=1
    mp[B]=mp[A]
    e2=(min(mp[a],mp[b]),max(mp[a],mp[b]))
    # find index in E1
    idx=None
    for k,ed in enumerate(E1):
        if ed==e2: idx=k; break
    if idx is None: return None,None
    return contract_idx(n1,E1,idx)

tests=[('K4',4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
       ('C6',6,[(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)]),
       ('E5',5,[(0,1),(0,3),(1,2),(2,4),(3,4)]),
       ('K4p',5,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(4,0),(4,1)])]
for name,n,E in tests:
    N,X,R=rr.N_X_R(n,[tuple(e) for e in E],(0,1,2,3))
    Z=Zpoly(n,E)
    print('==',name,'N=',N,'X=',X,'R=',R,'Z=',Z)
    m=len(E); hits=[]
    for i in range(m):
        for j in range(i+1,m):
            n1,E1=contract_idx(n,E,i); Z1=Zpoly(n1,E1)
            n2,E2=contract_idx(n,E,j); Z2=Zpoly(n2,E2)
            n12,E12=contract_both(n,E,i,j)
            Z12=Zpoly(n12,E12) if n12 is not None else [0]
            D=addp(mulp(Z1,Z2),mulp(Z,Z12),-1)
            for target,tname in ((N,'N'),(R,'R')):
                for k in range(0,7):
                    if [0]*k+target==D: hits.append((e_i if False else E[i],E[j],tname,k))
    print('   hits:',hits)
    # print a couple of D
    for i in range(min(3,m)):
        for j in range(i+1,min(4,m)):
            n1,E1=contract_idx(n,E,i); Z1=Zpoly(n1,E1)
            n2,E2=contract_idx(n,E,j); Z2=Zpoly(n2,E2)
            n12,E12=contract_both(n,E,i,j); Z12=Zpoly(n12,E12) if n12 is not None else [0]
            D=addp(mulp(Z1,Z2),mulp(Z,Z12),-1)
            print('    D',E[i],E[j],D)
