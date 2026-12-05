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
        if c[0]>0: return Fraction(0)
        if k==0: return Fraction(1)
        if c[1]==0:
            assert all(c[j]==0 for j in range(3,d+1)), c
            return Fraction(dfact(k))
        tot=Fraction(0)
        for j in range(2,d+1):
            if c[j]:
                cc=c[:]; cc[1]-=1; cc[j]-=1; cc[j-1]+=1
                tot+=c[j]*j*N(tuple(cc))
        return tot
    return N

def u_law(d,k,N):
    tot=Fraction(0); per={u:Fraction(0) for u in range(d+1)}
    counts=[0]*(d+1)
    def rec(pos, rem):
        nonlocal tot
        left=k-pos
        if pos==k:
            if rem!=0: return
            npf=N(tuple(counts))
            if npf==0: return
            mult=Fraction(math.factorial(k))
            for j in range(1,d+1): mult/=math.factorial(counts[j])
            w=mult
            for j in range(1,d+1): w*=Fraction(math.comb(d,j))**counts[j]
            w*=npf
            tot+=w
            for j in range(1,d+1):
                if counts[j]: per[d-j]+=w*Fraction(counts[j],k)
            return
        jlo=max(1, rem-(left-1)*d); jhi=min(d, rem-(left-1))
        for j in range(jlo, jhi+1):
            counts[j]+=1; rec(pos+1, rem-j); counts[j]-=1
    rec(0,2*k)
    return {u:per[u]/tot for u in range(d+1)}

print('=== validate DP vs exact enumeration ===')
D=json.load(open('logs/r1852_exact.json'))
for tag in ['4_4','4_5','4_6','3_3','3_4','3_5','3_6']:
    r=D[tag]; d=r['d']; k=r['k']; t0=time.time()
    N=make(d); law=u_law(d,k,N)
    ok=True
    for it in r['detail']:
        c=[0]*(d+1)
        for q in it['q']: c[q]+=1
        if N(tuple(c))!=it['npf']: ok=False; print('  MISMATCH',d,k,it['q'],N(tuple(c)),it['npf'])
    # compare rate (weighted law)
    tot=Fraction(0); per={u:Fraction(0) for u in range(d+1)}
    for it in r['detail']:
        c=[0]*(d+1)
        for q in it['q']: c[q]+=1
        npf=N(tuple(c))
        if npf==0: continue
        mult=Fraction(math.factorial(k))
        for j in range(1,d+1): mult/=math.factorial(c[j])
        w=mult
        for j in range(1,d+1): w*=Fraction(math.comb(d,j))**c[j]
        w*=npf
        tot+=w
        for j in range(1,d+1):
            if c[j]: per[d-j]+=w*Fraction(c[j],k)
    law2={u:per[u]/tot for u in range(d+1)}
    print('d=%d k=%d per-type match=%s law=%s (%.1fs)'%(d,k,ok,{u:str(law2[u]) for u in sorted(law2)},time.time()-t0))
