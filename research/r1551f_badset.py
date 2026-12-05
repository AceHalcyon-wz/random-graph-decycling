# -*- coding: utf-8 -*-
import os, random, importlib.util, json
from fractions import Fraction
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
D1=(0,1,0,1); D2=(0,1,1,0)
def c(p,k):
    p=rr.trim(p); return p[k] if k<len(p) else 0
def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E: par[f(a)]=f(b)
    return len({f(0),f(1),f(2),f(3)})==1
def plen(p): return len(rr.trim(p))
random.seed(31)
n=5
pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
tests=[(5,[(0,1),(0,2),(0,3),(1,2)])]
for tr in range(14):
    m=random.randint(4,8)
    E=sorted(random.sample(pairs,m))
    if conn(5,E): tests.append((5,E))
for (n2,E) in tests:
    P=rr.partition_polys(n2,E,T4)
    ZnotX=[]; ZnotY=[]; ZD1=[]; ZD2=[]; ZB8=[]; Zs=[]
    for p in PARTS:
        v=P.get(p,[0])
        Zs=rr.padd(Zs,v)
        if p[0]!=p[1]: ZnotX=rr.padd(ZnotX,v)
        if p[2]!=p[3]: ZnotY=rr.padd(ZnotY,v)
        if p[0]!=p[1] and p[2]!=p[3]:
            if p==D1: ZD1=rr.padd(ZD1,v)
            elif p==D2: ZD2=rr.padd(ZD2,v)
            else: ZB8=rr.padd(ZB8,v)
    ZB5=[]
    for p in [(0,1,0,2),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,3)]:
        ZB5=rr.padd(ZB5,P.get(p,[0]))
    N,X,R=rr.N_X_R(n2,E,T4)
    N8=rr.psub(rr.pmul(ZnotX,ZnotY),rr.pmul(Zs,ZB8))
    N5=rr.psub(rr.pmul(ZnotX,ZnotY),rr.pmul(Zs,ZB5))
    eq=lambda a,b: all(x==0 for x in rr.trim(rr.psub(a,b)))
    print('E=',E)
    print('  eqN8',eq(N,N8),'eqN5',eq(N,N5),' X==ZD1-ZD2',eq(X,rr.psub(ZD1,ZD2)))
    print('  degrees: ZnotX',plen(ZnotX)-1,'ZnotY',plen(ZnotY)-1,'Zs',plen(Zs)-1,'ZB8',plen(ZB8)-1,'ZB5',plen(ZB5)-1,'N',plen(N)-1,'X',plen(X)-1,'R',plen(R)-1)
    print('  coeffs: N',rr.trim(N),' X',rr.trim(X),' R',rr.trim(R),' ZB8',rr.trim(ZB8))
