# -*- coding: utf-8 -*-
import sys, math
from fractions import Fraction
from functools import lru_cache
sys.stdout.reconfigure(encoding='utf-8')
def dfact(n): return math.factorial(2*n)//(2**n*math.factorial(n))
d=3
N=None
@lru_cache(maxsize=None)
def Nf(counts):
    c=list(counts); k=sum(c[1:])
    s=sum(j*c[j] for j in range(1,d+1))
    if s!=2*k:
        print('INVARIANT VIOLATION',c,'k',k,'sum',s); raise SystemExit
    if c[1]==0:
        for j in range(3,d+1):
            if c[j]: print('BAD BASE',c,'k',k); raise SystemExit
        return Fraction(dfact(k))
    tot=Fraction(0)
    for j in range(2,d+1):
        if c[j]:
            cc=c[:]; cc[1]-=1; cc[j]-=1
            tot+=c[j]*j*Nf(tuple(cc))
    return tot
def enumerate_states(d,k):
    out=[]
    def rec(pos,rem,counts):
        if pos==k:
            if rem==0: out.append(tuple([0]+counts[1:]))
            return
        left=k-pos
        for j in range(1,d+1):
            if j*(left)>rem or rem>j*left and False: pass
            counts[j]+=1; rec(pos+1,rem-j,counts); counts[j]-=1
    rec(0,2*k,[0]*(d+1))
    return out
for k in [3,4]:
    st=enumerate_states(d,k)
    print('k',k,'nstates',len(st))
    for c in st:
        s=sum(j*c[j] for j in range(1,d+1))
        if s!=2*k: print('  bad state',c,s)
    for c in st[:3]:
        try:
            print('  N',c,Nf(c))
        except SystemExit: pass
