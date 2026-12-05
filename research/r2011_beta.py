# -*- coding: utf-8 -*-
import sys, math
sys.path.insert(0,'research')
from r2008_set import solve
from mpmath import mpf, log, loggamma, exp
def lnEXraw_cm(n,d):
    k=n*d//(2*d-2); m=n-k; dm=d*m
    # p_n = (dk)_{dm} (2k-1)!! / (dn-1)!!
    lnp = (loggamma(d*k+1)-loggamma(d*k-dm+1)) + (loggamma(2*k+1)-(mpf(2*k)/2)*log(2)-loggamma(mpf(2*k)/2+1)) - (loggamma(d*n+1)-(mpf(d*n)/2)*log(2)-loggamma(mpf(d*n)/2+1))
    lnC = loggamma(mpf(n)+1)-loggamma(mpf(m)+1)-loggamma(mpf(k)+1)
    return float(lnC+lnp)
meas={12:0.0593,15:0.0639,18:0.0689,21:0.0809,24:0.0960}
print('d=4: n  lnEXraw/n  lnEXpf/n  beta_ann(pred)  measured')
for n in (12,15,18,21,24,30,36,48,60,96,144,192,300):
    k,lnEX,Bk=solve(4,n)
    h=lnEXraw_cm(n,4)/n; b=h-float(lnEX)/n
    print('%4d %.5f %.5f %.5f %s'%(n,h,float(lnEX)/n,b,('%.4f'%meas[n]) if n in meas else ''))
print('limit beta_ann = 0.287682-0.17441 =', 0.287682-0.17441)
print('d=3 check')
for n in (16,20,24):
    k,lnEX,Bk=solve(3,n)
    h=lnEXraw_cm(n,3)/n
    print('%4d raw=%.5f pf=%.5f beta=%.5f'%(n,h,float(lnEX)/n,h-float(lnEX)/n))
