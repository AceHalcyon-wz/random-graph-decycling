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
out={}
prev=None
for n in [1500,1800,2400,3000,3600,4800,6000,7200,9000,12000]:
    t0=time.time(); r=ratio_raw(n,4); g=2.0-r; out[n]=r
    s='n=%5d ratio=%.9f gap=%.7f gap*n=%.4f'%(n,r,g,g*n)
    if prev:
        th=math.log(prev[1]/g)/math.log(n/prev[0])
        s+='  theta=%.3f'%th
    print(s+'  (%.1fs)'%(time.time()-t0)); prev=(n,g)
json.dump(out,open('logs/r2023_cm_ratio_big2.json','w'))
