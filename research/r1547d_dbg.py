# -*- coding: utf-8 -*-
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding='utf-8')
import r1531a_Rrec as rr
n=5; E=[(0,1),(0,2),(0,3),(1,2)]
Z=rr.partition_polys(n,E,(0,1,2,3))
for k,v in Z.items(): print(k, rr.trim(v))
N,X,R=rr.N_X_R(n,E)
print('N',rr.trim(N)); print('X',rr.trim(X)); print('R',rr.trim(R))
