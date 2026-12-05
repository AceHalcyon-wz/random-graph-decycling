# -*- coding: utf-8 -*-
import sys, math, json
from fractions import Fraction
from functools import lru_cache
sys.stdout.reconfigure(encoding='utf-8')
def dfact(n): return math.factorial(2*n)//(2**n*math.factorial(n))
D=json.load(open('logs/r1852_exact.json'))
for tag in ['3_3','3_4','4_4','4_5']:
    r=D[tag]; d=r['d']; k=r['k']
    bad=[]
    for it in r['detail']:
        c=[0]*(d+1)
        for q in it['q']: c[q]+=1
        s=sum(j*c[j] for j in range(1,d+1))
        if c[1]==0 and any(c[j] for j in range(3,d+1)):
            bad.append((it['q'],c,s,2*k))
    print('d=%d k=%d bad',len(bad),bad[:3])
