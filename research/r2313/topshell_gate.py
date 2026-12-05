# -*- coding: utf-8 -*-
"""Random-graph gate for the top-shell identity ab+ac+bc = n*tau (equivalently T_{2n-4}=c^2)."""
import sys, random, math
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

def check(H,nv,terms=(0,1,2)):
    info={}
    for m in range(1<<len(H)):
        r=finfo(m,H,nv,terms)
        if r is not None: info[m]=r
    cnt={}
    for m,(cl,comp) in info.items():
        cnt[(cl,m.bit_count())]=cnt.get((cl,m.bit_count()),0)+1
    z=lambda cl,r: cnt.get((cl,r),0)
    a=z('a',nv-2); b=z('b',nv-2); c=z('c',nv-2); n=z('n',nv-3); tau=z('e',nv-1)
    lhs=a*b+a*c+b*c; rhs=n*tau
    return lhs,rhs,a,b,c,n,tau

random.seed(20261106)
bad=0; tested=0
for trial in range(300):
    nv=random.choice([5,6,7,8])
    allpairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    m=random.randint(nv-1, min(len(allpairs), 15))
    H=random.sample(allpairs,m)
    if max(len(H),0)>15: continue
    lhs,rhs,a,b,c,n,tau=check(H,nv)
    tested+=1
    if lhs!=rhs:
        bad+=1
        if bad<=5: print('FAIL',nv,H,lhs,rhs,a,b,c,n,tau,flush=True)
print('tested',tested,'bad',bad,flush=True)
# structured: random 3-regular-ish and random trees plus extra
for trial in range(40):
    nv=random.choice([6,7,8])
    allpairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    random.shuffle(allpairs)
    # random subset biased to be sparse
    H=allpairs[:random.randint(nv, min(len(allpairs),14))]
    lhs,rhs,a,b,c,n,tau=check(H,nv)
    if lhs!=rhs: print('FAIL2',nv,H,lhs,rhs,flush=True)
print('structured done',flush=True)
