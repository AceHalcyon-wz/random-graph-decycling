# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
import json
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1962_cycles.py',encoding='utf-8').read().split('def test(')[0])
rng=Rng(41012); n,d,k=12,4,8
e=sample_dregular(n,d,rng,500)
cyc=cycles_all(n,e,k)
print('cycles',len(cyc))
def ecount(A):
    return sum(1 for a,b in e if (A>>a)&1 and (A>>b)&1)
S2=[0]; raw=[0]
def rec(floor,covered,total,weight):
    if total==k:
        if ecount(covered)==k: S2[0]+=weight; raw[0]+=1
        return
    for mask,path in cyc:
        mn=(mask&-mask).bit_length()-1
        if mn<floor or (mask&covered) or total+len(path)>k: continue
        rec(mn+1,covered|mask,total+len(path),weight*2)
rec(0,0,0,1)
print('S2',S2[0],'raw',raw[0])
Xr,pfm=scan_pf(n,d,e,k)
print('Xpf',len(pfm),'Xraw',Xr)
S1=sum(2**comps_count(n,e,A) for A in pfm)
print('S1',S1)
# 直接检查：pf 集里 k=8 的 A，其 e(A) 是否 =8
print('ecounts of pf sets',sorted(set(ecount(A) for A in pfm)))
