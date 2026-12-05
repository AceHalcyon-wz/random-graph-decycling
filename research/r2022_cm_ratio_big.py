# -*- coding: utf-8 -*-
# r2022_cm_ratio_big.py : 大 n 的 CM raw 比率与渐近拟合
import math, json
from math import lgamma, log, exp
import importlib.util as iu
spec=iu.spec_from_file_location('r2021','research/r2021_cm_ratio.py')
# 直接复用函数定义（避免执行模块级循环）：手动拷贝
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
import time
out={}
for n in [60,90,120,150,180,240,300,360,420,480,600,720,900,1080,1200,1500]:
    t0=time.time(); r=ratio_raw(n,4); out[n]=r
    print('n=%4d ratio=%.8f  gap_to_2=%.6f  gap*sqrt(n)=%.5f  (%.1fs)'%(n,r,2.0-r,(2.0-r)*math.sqrt(n),time.time()-t0))
json.dump(out,open('logs/r2022_cm_ratio_big.json','w'))
