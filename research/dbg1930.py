# -*- coding: utf-8 -*-
# dbg1930: where is the exact integer saddle for d=4 n=1500 m=500?
import numpy as np, math
from scipy.special import gammaln as LG
d,n,m=4,1500,500
tot=LG(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG(d*n/2.0+1.0)
lnC=lambda a,b: LG(a+1.0)-LG(b+1.0)-LG(a-b+1.0)
rows=[]
for s in range(120,230):
    N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
    need=N1+N2+N3-N4
    xlo=max(0,-(-need//2)); xhi=min(N1,N3)
    if xhi<xlo: continue
    x=np.arange(xlo,xhi+1,dtype=np.float64)
    e44=(N4-N1-N2-N3+2*x)/2.0
    lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
        -LG(x+1.0)-LG(N1-x+1.0)-LG(N2+1.0)-LG(N3-x+1.0)
        -(e44*math.log(2.0)+LG(e44+1.0)))
    i=int(np.argmax(lc)); mx=float(lc[i])
    lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
    rows.append((s,xlo,xhi,int(x[i]),mx,lnN+mx-tot))
rows.sort(key=lambda t:-t[5])
print('top 8 s by summand:')
for r in rows[:8]: print('  s=%4d x*=%-5d xlo=%-5d xhi=%-5d lc=%.4f summand=%.6f'%r[:6])
print('profile around s=166:')
for r in rows:
    if 160<=r[0]<=175: print('  s=%4d x*=%-5d summand=%.6f'%(r[0],r[3],r[5]))
