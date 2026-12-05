# -*- coding: utf-8 -*-
"""Cross-check: T_top = c^2 and n/tau = Q(R_uv,R_vw,R_uw) via Laplacian pseudo-inverse."""
import sys, random
import numpy as np
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

def counts(H,nv,terms=(0,1,2)):
    info={}
    for m in range(1<<len(H)):
        r=finfo(m,H,nv,terms)
        if r is not None: info[m]=r
    cnt={}
    for m,(cl,comp) in info.items():
        cnt[(cl,m.bit_count())]=cnt.get((cl,m.bit_count()),0)+1
    z=lambda cl,r: cnt.get((cl,r),0)
    return z('a',nv-2),z('b',nv-2),z('c',nv-2),z('n',nv-3),z('e',nv-1)

def resist(H,nv):
    L=np.zeros((nv,nv))
    for i,j in H:
        L[i,i]+=1; L[j,j]+=1; L[i,j]-=1; L[j,i]-=1
    Lp=np.linalg.pinv(L)
    R={}
    for (i,j) in [(0,1),(1,2),(0,2)]:
        e=np.zeros(nv); e[i]=1; e[j]=-1
        R[(i,j)]=float(e@Lp@e)
    return R

random.seed(7)
bad=0; tested=0
for trial in range(40):
    nv=random.choice([5,6,7,8])
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    H=random.sample(pairs, random.randint(nv, min(len(pairs),14)))
    a,b,c,n,tau=counts(H,nv)
    if tau==0: continue
    x=resist(H,nv)[(0,1)]; y=resist(H,nv)[(1,2)]; z=resist(H,nv)[(0,2)]
    S=(x+y+z)/2
    Q=x*y+y*z+z*x-S*S
    tested+=1
    ok=abs(Q - n/tau) < 1e-6*max(1,n/tau)
    ok2=abs(c - tau*(S-z)) < 1e-6*max(1,c)
    ok3=(a*b+a*c+b*c==n*tau)
    if not (ok and ok2 and ok3):
        bad+=1
        print('FAIL',nv,H,'Q',Q,'n/tau',n/tau,'c',c,'tau(S-z)',tau*(S-z),'ab+ac+bc',a*b+a*c+b*c,'ntau',n*tau,flush=True)
print('tested',tested,'bad',bad,flush=True)
