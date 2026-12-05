# -*- coding: utf-8 -*-
"""Top-degree T_c coefficients and class counts by rank for named graphs."""
import sys, math
from collections import Counter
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
    top=2*(nv-1)-2  # 2n-4
    # T_top = (B+C)(A+C) - N*T
    def z(cl,r): return cnt.get((cl,r),0)
    A=z('a',nv-2); B=z('b',nv-2); C=z('c',nv-2)
    N=z('n',nv-3); T=z('e',nv-1)
    Ttop=(B+C)*(A+C)-N*T
    r=math.isqrt(Ttop) if Ttop>=0 else -1
    print(name,'n',nv,'topdeg',top,'a,b,c',A,B,C,'n',N,'tau',T,'Ttop',Ttop,'sqrt?',r*r==Ttop,r,flush=True)
