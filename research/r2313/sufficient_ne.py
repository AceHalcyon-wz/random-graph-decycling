# -*- coding: utf-8 -*-
"""Test the sufficient inequality ab+ac+bc >= ne coefficientwise (would prove K)."""
import sys
from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

HOST = {
 'K4': ([(i,j) for i in range(4) for j in range(i+1,4)],4),
 'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
 'K6': ([(i,j) for i in range(6) for j in range(i+1,6)],6),
 'Q3': ([(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],8),
 'W5': ([(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,1)],6),
 'W4': ([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5),
 'C5': ([(0,1),(1,2),(2,3),(3,4),(4,0)],5),
 'K33': ([(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)],6),
 'Petersen': ([(0,1),(1,2),(2,3),(3,4),(4,0),(0,5),(1,6),(2,7),(3,8),(4,9),(5,7),(7,9),(9,6),(6,8),(8,5)],10),
}
def vecs(H,nv):
    info={}
    for m in range(1<<len(H)):
        f=finfo(m,H,nv)
        if f is not None: info[m]=f
    v=defaultdict(lambda: np.zeros(nv,dtype=np.int64))
    for m,(cl,comp) in info.items(): v[cl][m.bit_count()]+=1
    return v
for name,(H,nv) in HOST.items():
    v=vecs(H,nv)
    P=np.zeros(2*nv-1,dtype=np.int64)
    for x,y in [('a','b'),('a','c'),('b','c')]:
        P+=np.convolve(v[x],v[y])
    Q=np.convolve(v['n'],v['e'])
    diff=P-Q
    ok=bool(np.all(diff>=0))
    print(name,'ab+ac+bc>=ne?',ok,'min',int(diff.min()),'at',int(np.argmin(diff)) if not ok else None,
          'diff',[int(x) for x in diff],flush=True)
