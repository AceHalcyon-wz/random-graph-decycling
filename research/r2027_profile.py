# -*- coding: utf-8 -*-
# r2023_cm_ratio_big2.py : 更大 n，确定 gap=2-ratio 的幂次与极限
import math, json, time
from math import lgamma, log, exp
def ldfact_half(x):
    k=x//2
    return lgamma(2*k+1)-lgamma(k+1)-k*log(2.0)
def lnQ(n,d,m,t):
    nb=[n-2*m+t, m-t, t, m-t]; s=[d*x for x in nb]; N=d*n
    jmax=min(s[1],s[3]); terms=[]
    for j in range(0,jmax+1):
        R=s[1]+s[2]+s[3]-2*j
        if s[0]-R<0: continue
        if (s[0]-R)%2: continue
        lt=lgamma(s[1]+1)+lgamma(s[3]+1)-lgamma(j+1)-lgamma(s[1]-j+1)-lgamma(s[3]-j+1)
        lt+=lgamma(s[0]+1)-lgamma(s[0]-R+1)+ldfact_half(s[0]-R)
        terms.append(lt)
    mx=max(terms)
    return -ldfact_half(N)+mx+log(sum(exp(x-mx) for x in terms))
def lnw(n,m,t):
    nm=n-m
    return (lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1)+lgamma(nm+1)-lgamma(m-t+1)-lgamma(nm-m+t+1)
            -(lgamma(n+1)-lgamma(m+1)-lgamma(nm+1)))
def lnp(n,d,k,m):
    return d*m*log(2.0)+lgamma(d*k+1)+lgamma(d*n/2.0+1)-lgamma(k+1)-lgamma(d*n+1)
def ratio_raw(n,d):
    k=n*d//(2*d-2); m=n-k; lp=lnp(n,d,k,m)
    mx=-1e18; terms=[]
    for t in range(max(0,2*m-n), m+1):
        v=lnw(n,m,t)+lnQ(n,d,m,t)-2*lp
        terms.append(v); mx=max(mx,v)
    return exp(mx+log(sum(exp(v-mx) for v in terms)))

import math
n=600; d=4; k=int(n*d/6); m=n-k; lp=lnp(n,d,k,m)
rows=[]
for t in range(max(0,2*m-n), m+1):
    lw=lnw(n,m,t); lQ=lnQ(n,d,m,t)
    rows.append((t, math.exp(lw), math.exp(lQ-2*lp), lw, lQ-2*lp, lw+lQ-2*lp))
tot=sum(math.exp(r[5]) for r in rows)
print('total ratio=%.6f'%tot)
i=max(range(len(rows)), key=lambda j:rows[j][5])
print('summand max at t=%d u=%.5f (b^2=%.5f): w=%.4g f=%.4g summand=%.4g'%(rows[i][0],rows[i][0]/n,1/9,rows[i][1],rows[i][2],math.exp(rows[i][5])))
j=max(range(len(rows)), key=lambda i:rows[i][2])
print('f max  at t=%d u=%.5f : w=%.4g f=%.4g'%(rows[j][0],rows[j][0]/n,rows[j][1],rows[j][2]))
print(' f at t=0: %.4g (ln=%.4f, per n %.5f)'%(rows[0][2],rows[0][4],rows[0][4]/n))
for frac in (0.02,0.04,0.06,0.08,0.09,0.10,0.11,0.12,0.14,0.2):
    tt=int(frac*n)
    r=[x for x in rows if x[0]==tt]
    if r: print(' u=%.2f t=%3d w=%.4g f=%.4g summand=%.4g'%(frac,tt,r[0][1],r[0][2],math.exp(r[0][5])))
