# -*- coding: utf-8 -*-
import sys, math, json
sys.path.insert(0,'research')
from r2005_cmformula_fixed import EX_l
out={}
for d,ns in ((4,list(range(12,181,6))),(3,list(range(8,121,8)))):
    rows=[]
    for n in ns:
        k=n*d//(2*d-2)
        per=[EX_l(d,n,L) for L in range(1,k+1)]
        single=sum(per); lo=per[0]+per[1]; cy=sum(per[2:])
        rows.append((n,k,single,lo,cy))
        print('d=%d n=%3d k=%2d single=%.4g ln/n=%.5f | lo=%.4g cyc3=%.4g ln cyc3/n=%.5f'%(d,n,k,single,math.log(single)/n,lo,cy,math.log(cy)/n))
    out[d]=rows
json.dump({str(k):v for k,v in out.items()},open('logs/r2007_rates.json','w'))
# fit ln(single)/n = a + b/n for the tail
for d,rows in out.items():
    tail=[(r[0],math.log(r[2])) for r in rows if r[0]>=rows[-1][0]*0.5]
    A=sum(1 for _ in tail); sx=sum(1/r[0] for r in tail); sy=sum(l for _,l in tail)
    sxx=sum(1/r[0]**2 for r in tail); sxy=sum(l/r[0] for r,l in tail)
    det=A*sxx-sx*sx; b=(A*sxy-sx*sy)/det; a=(sy*sxx-sx*sxy)/det
    print('d=%d fit ln single = a*n + b with a=%.5f b=%.3f (tail %d..%d)'%(d,a,b,tail[0][0],tail[-1][0]))
