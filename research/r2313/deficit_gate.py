# -*- coding: utf-8 -*-
"""Gate: D = ne - (ab+ac+bc) >= 0 and D <= c(c+n) on named + random graphs."""
import sys, random
from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

def vecs(H,nv):
    info={}
    for m in range(1<<len(H)):
        f=finfo(m,H,nv)
        if f is not None: info[m]=f
    v=defaultdict(lambda: np.zeros(nv,dtype=np.int64))
    for m,(cl,comp) in info.items(): v[cl][m.bit_count()]+=1
    return v

def check(H,nv):
    v=vecs(H,nv)
    ab=np.convolve(v['a'],v['b']); ac=np.convolve(v['a'],v['c']); bc=np.convolve(v['b'],v['c'])
    P=ab+ac+bc; ne=np.convolve(v['n'],v['e'])
    D=ne-P
    c2=np.convolve(v['c'],v['c']); cn=np.convolve(v['c'],v['n'])
    R=c2+cn
    return D,R

random.seed(20261107)
badD=0; badR=0; tested=0; tight=0
for trial in range(200):
    nv=random.choice([5,6,7,8])
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    H=random.sample(pairs, random.randint(nv, min(len(pairs),14)))
    D,R=check(H,nv)
    if not (v:=D>=0).all(): badD+=1
    if not (D<=R).all(): badR+=1
    if (D==R).any(): tight+=1
    tested+=1
print('random tested',tested,'D<0',badD,'D>c(c+n)',badR,'has tight degree',tight,flush=True)
# named
HOST = {
 'K4': ([(i,j) for i in range(4) for j in range(i+1,4)],4),
 'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
 'K6': ([(i,j) for i in range(6) for j in range(i+1,6)],6),
 'Q3': ([(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],8),
 'W5': ([(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,1)],6),
 'K33': ([(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)],6),
 'Petersen': ([(0,1),(1,2),(2,3),(3,4),(4,0),(0,5),(1,6),(2,7),(3,8),(4,9),(5,7),(7,9),(9,6),(6,8),(8,5)],10),
}
for name,(H,nv) in HOST.items():
    D,R=check(H,nv)
    print(name,'D',[int(x) for x in D],'R',[int(x) for x in R],'slack',[int(x) for x in R-D],flush=True)
