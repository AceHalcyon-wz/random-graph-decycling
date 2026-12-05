# -*- coding: utf-8 -*-
"""Full T_c polynomials for named graphs; test real-rootedness and log-concavity."""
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
for name,(H,nv) in HOST.items():
    info={}
    for m in range(1<<len(H)):
        f=finfo(m,H,nv)
        if f is not None: info[m]=f
    # count vectors by class and rank
    vec=defaultdict(lambda: np.zeros(nv, dtype=np.int64))
    for m,(cl,comp) in info.items():
        vec[cl][m.bit_count()]+=1
    # T_m = sum_{cl in A, cl2 in B} conv - sum_{r} n_r Z_{m-r}
    Z=sum(vec.values())
    T=np.zeros(2*nv+1,dtype=np.int64)
    for c1 in 'nbc':
        for c2 in 'nac':
            T[:2*nv-1] += np.convolve(vec[c1],vec[c2])
    T[:2*nv-1] -= np.convolve(vec['n'],Z)
    deg=np.max(np.nonzero(T)[0])
    coeffs=[int(T[k]) for k in range(deg+1)]
    print(name,'deg',deg,'T',coeffs,flush=True)
    if coeffs[0]==0:
        poly=coeffs[1:]
    else:
        poly=coeffs
    r=np.roots(list(reversed(poly))) if len(poly)>1 else np.array([])
    real=max((abs(x.imag) for x in r), default=0.0)
    print('  roots max|Im|',real,'all real?',real<1e-6*max(1,max(abs(x) for x in r) if len(r) else 1),flush=True)
    logs=[poly[i]*poly[i+2]-poly[i+1]*poly[i+1] for i in range(len(poly)-2)]
    print('  logconcave',all(x>=0 for x in logs),'min',min(logs) if logs else None,flush=True)
