# -*- coding: utf-8 -*-
"""Second-top coefficient T_{2n-5} for named graphs: values and factorizations."""
import sys
from collections import Counter
import sympy as sp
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
    cnt=Counter((info[m][0], m.bit_count()) for m in info)
    z=lambda cl,r: cnt.get((cl,r),0)
    A2=z('a',nv-2)+z('b',nv-2)+z('c',nv-2)
    B2=z('a',nv-2)+z('c',nv-2)
    A3=z('a',nv-3)+z('b',nv-3)+z('c',nv-3)+z('n',nv-3)
    B3=z('a',nv-3)+z('c',nv-3)+z('n',nv-3)
    Z2=z('n',nv-2)+z('a',nv-2)+z('b',nv-2)+z('c',nv-2)+z('e',nv-2)
    n3=z('n',nv-3); n4=z('n',nv-4); tau=z('e',nv-1)
    T=A2*B3+A3*B2-n3*Z2-n4*tau
    c=z('c',nv-2)
    print(name,'T_2n-5',T,'factor',sp.factorint(abs(T)) if T else 0,'c',c,'c^2',c*c,'ratio',(T/c if c else None),flush=True)
