# -*- coding: utf-8 -*-
import os, importlib.util
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
D1=(0,1,0,1); D2=(0,1,1,0)
E=[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]
n=6
P=rr.partition_polys(n,E,T4)
for pi in PARTS:
    v=rr.trim(P.get(pi,[0]))
    print(pi,[int(x) for x in v])
ZnotX=[]; ZnotY=[]; ZB=[]; ZD1=[]; ZD2=[]; Zs=[]
for pi in PARTS:
    v=P.get(pi,[0]); Zs=rr.padd(Zs,v)
    if pi[0]!=pi[1]: ZnotX=rr.padd(ZnotX,v)
    if pi[2]!=pi[3]: ZnotY=rr.padd(ZnotY,v)
    if pi[0]!=pi[1] and pi[2]!=pi[3]:
        if pi==D1: ZD1=rr.padd(ZD1,v)
        elif pi==D2: ZD2=rr.padd(ZD2,v)
        else: ZB=rr.padd(ZB,v)
print('Z',[int(x) for x in rr.trim(Zs)])
print('ZnotX',[int(x) for x in rr.trim(ZnotX)])
print('ZnotY',[int(x) for x in rr.trim(ZnotY)])
print('ZB',[int(x) for x in rr.trim(ZB)])
print('ZD1',[int(x) for x in rr.trim(ZD1)])
print('ZD2',[int(x) for x in rr.trim(ZD2)])

