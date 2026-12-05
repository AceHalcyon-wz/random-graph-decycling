# -*- coding: utf-8 -*-
import sys, math, json, time
from fractions import Fraction
from functools import lru_cache
sys.stdout.reconfigure(encoding='utf-8')
def dfact(n): return math.factorial(2*n)//(2**n*math.factorial(n))
def make(d):
    @lru_cache(maxsize=None)
    def N(counts):
        c=list(counts); k=sum(c[1:])
        if c[0]>0: return 0
        if k==0: return 1
        if c[1]==0:
            return dfact(k)
        tot=0
        for j in range(2,d+1):
            if c[j]:
                cc=c[:]; cc[1]-=1; cc[j]-=1; cc[j-1]+=1
                tot+=c[j]*j*N(tuple(cc))
        return tot
    return N
def types(d,k):
    out=[]; counts=[0]*(d+1)
    def rec(pos,rem):
        left=k-pos
        if pos==k:
            if rem==0: out.append(tuple(counts))
            return
        jlo=max(1,rem-(left-1)*d); jhi=min(d,rem-(left-1))
        for j in range(jlo,jhi+1):
            counts[j]+=1; rec(pos+1,rem-j); counts[j]-=1
    rec(0,2*k); return out
def ulaw(d,k,N):
    lg=math.lgamma
    logws=[]; 
    for c in types(d,k):
        n=N(c)
        if not n: continue
        lw=lg(k+1)
        for j in range(1,d+1):
            if c[j]: lw-=lg(c[j]+1); lw+=c[j]*math.log(math.comb(d,j))
        lw+=math.log(n)
        logws.append((lw,c))
    m=max(w for w,_ in logws)
    tot=0.0; per=[0.0]*(d+1)
    for lw,c in logws:
        w=math.exp(lw-m); tot+=w
        for j in range(1,d+1):
            if c[j]: per[d-j]+=w*c[j]/k
    return [x/tot for x in per], tot, m
res={}
for d,ks in [(4,list(range(4,31))+[35,40,50,60,80,100]),(5,list(range(5,21))+[25,30,40,50]),(6,list(range(6,17))+[20,25,30])]:
    N=make(d); print('=== d=%d ==='%d)
    lim=[math.comb(d-1,u)*((d-2)/(d-1))**u*(1/(d-1))**(d-1-u) for u in range(d+1)]
    rows=[]
    for k in ks:
        t0=time.time(); law,tot,m=ulaw(d,k,N)
        rows.append((k,law))
        dev=[law[u]-lim[u] for u in range(d)]
        print(' k=%3d law=%s  dev*1e3=%s  (%.1fs)'%(k,' '.join('%.5f'%x for x in law),' '.join('%+.2f'%(1000*x) for x in dev),time.time()-t0))
    res[d]=[(k,law) for k,law in rows]
json.dump({str(d):[[k,law] for k,law in v] for d,v in res.items()}, open('logs/r1866_ulaw.json','w'))
print('saved')
