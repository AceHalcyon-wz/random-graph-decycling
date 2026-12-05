# -*- coding: utf-8 -*-
# r1959_pred_beta.py : 用解析 h_ann(n) + R1676 的 h_pf(n)=0.1708+0.247/n 预测 beta_sim(n)
import json,math
from math import comb,log,lgamma
def lfact(m): return lgamma(m+1.0)
def lp(n,d,k):
    dn=d*n; dm=d*(n-k); dk=d*k
    return dm*log(2.0)+lfact(dk)+lfact(dn//2)-lfact(k)-lfact(dn)
print('d=4: beta_pred(n)=h_ann(n)-0.1708-0.0859/n   (R_n=1.1748 => lnR/n=0.1611/n, h_pf=0.1708+0.247/n)')
for n in (12,15,18,21,24,30,36,42,48,60,90):
    k=2*n//3
    if n*4%2 or k*2!=4*n//2: pass
    hann=log(comb(n,k)*math.exp(lp(n,4,k)))/n
    b=hann-0.1708-(0.247-0.1611)/n
    print(' n=%2d k=%2d h_ann=%.4f beta_pred=%.4f'%(n,k,hann,b))
print()
print('d=3: R_3=1.2661 lnR_3=0.2360; h_pf(3)=0.3390+? (R1676 c=0.0255 => h_pf=0.3390+0.0255/n)')
for n in (12,16,20,24,32,40,48):
    k=3*n//4
    hann=log(comb(n,k)*math.exp(lp(n,3,k)))/n
    b=hann-0.3390-(0.0255-0.2360)/n
    print(' n=%2d k=%2d h_ann=%.4f beta_pred=%.4f'%(n,k,hann,b))
print()
# beta_inf by d and d_pf*
h={3:0.434911,4:0.287682,5:0.059236}
b_inf={3:0.434911-0.3390,4:0.287682-0.1708,5:0.1226}
print('beta_inf:',{d:round(v,4) for d,v in b_inf.items()})
for t in (0.70,0.729,0.735,0.75):
    d=4+t
    if 0<t<1:
        hv=h[4]+t*(h[5]-h[4]); bv=b_inf[4]+t*(b_inf[5]-b_inf[4])
        print(' d=%.3f  h=%.4f  beta=%.4f  diff=%+.4f'%(d,hv,bv,hv-bv))
