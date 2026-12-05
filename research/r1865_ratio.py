# -*- coding: utf-8 -*-
import sys, math, json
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
            assert all(c[j]==0 for j in range(3,d+1)), c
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
for d in [3,4,5]:
    N=make(d)
    print('===== d=%d ====='%d)
    for k in range(max(2,d-1), 8 if d<5 else 7):
        tot=dfact(k); rows=[]
        for c in types(d,k):
            n=N(c)
            if n: rows.append((c,n,Fraction(n,tot)))
        print(' k=%d  (2k-1)!!=%d  ntypes_with_npf=%d'%(k,tot,len(rows)))
        for c,n,fr in rows:
            print('   c=%s  N=%d  ratio=%s  numfac=%s'%(c,n,fr,fr))
