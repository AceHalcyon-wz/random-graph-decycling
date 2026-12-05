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

from math import lgamma
import sys, json
sys.path.insert(0,'research')
from r2008_set import solve
def lnC(n,r): return lgamma(n+1)-lgamma(r+1)-lgamma(n-r+1)
def lnp(n,d,k,m): return d*m*log(2.0)+lgamma(d*k+1)+lgamma(d*n/2.0+1)-lgamma(k+1)-lgamma(d*n+1)
meas={('d4',12):(1.79645408872939,0.01813972636324246),('d4',15):(1.7936,0.0228),('d4',18):(1.7402,0.0325),
      ('d4',21):(1.896475,0.095132),('d4',24):(2.696211,0.596892),
      ('d3',16):(1.219144,0.011974),('d3',20):(1.251157,0.021783),('d3',24):(1.267368,0.062410)}
res={}
print('%4s %3s %10s %9s %14s %9s %9s %9s'%('d','n','ratio_raw','U_n','ratio_pf','Vbar','Vbar/U^2','lnU/n'))
for d,ns in ((4,[12,15,18,21,24,30,36,48,60]),(3,[16,20,24,32])):
    for n in ns:
        rr=ratio_raw(n,d)
        k=int(n*d/(2*d-2)); m=n-k
        k2,lnEX,Bk=solve(d,n); lnEXpf_cm=float(lnEX)
        lnU = lnEXpf_cm-lnC(n,k)-lnp(n,d,k,m)
        U=math.exp(lnU)
        pf=meas.get(('d%d'%d,n))
        vb = (pf[0]*U*U/rr) if pf else None
        res['%d_%d'%(d,n)]={'ratio_raw':rr,'U':U,'lnU_per_n':lnU/n,'ratio_pf':pf[0] if pf else None,'Vbar':vb}
        print('%4d %3d %10.5f %9.5f %14s %9s %9s %9.5f'%(d,n,rr,U,('%.4f+-%.3f'%pf if pf else '-'),
              ('%.4f'%vb if vb else '-'), ('%.4f'%(vb/(U*U)) if vb else '-'), lnU/n))
json.dump(res,open('logs/r2025_cm_chain.json','w'))
