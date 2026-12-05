# -*- coding: utf-8 -*-
"""Quick census: forest counts and bad/pos counts for Q3 and K6."""
import sys, time
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
K6 = [(i,j) for i in range(6) for j in range(i+1,6)]
K5 = [(i,j) for i in range(5) for j in range(i+1,5)]

def census(H,nv,label):
    t0=time.time(); F=[]; info={}
    for mask in range(1<<len(H)):
        f=finfo(mask,H,nv)
        if f is not None:
            F.append(mask); info[mask]=f
    cls={}
    for mask in F: cls[info[mask][0]]=cls.get(info[mask][0],0)+1
    bad=sum(1 for R in F for B in F if info[R][0]=='n')
    pos=sum(1 for R in F for B in F if info[R][0] in {'n','b','c'} and info[B][0] in {'n','a','c'})
    print(label,'edges',len(H),'forests',len(F),'classes',cls,'bad',bad,'pos',pos,'%.2fs'%(time.time()-t0),flush=True)

census(Q3,8,'Q3')
census(K6,6,'K6')
