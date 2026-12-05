# -*- coding: utf-8 -*-
exec(open('research/r1993_cmformula.py').read().split('pts=json.load')[0])
for (n,d) in [(6,4),(8,3),(12,4),(16,3)]:
    k=n*d//(2*d-2)
    per={}
    tot=0.0
    for L in range(3,k+1):
        ey=comb(n,L)*factorial(L-1)//2*EX_T2(d,n,k,L)
        per[L]=ey; tot+=ey
    print('n=%2d d=%d k=%2d formula connected(simple cycles)=%.4f  per-L=%s'%(n,d,k,tot,{L:round(v,4) for L,v in per.items() if v>1e-4}))
