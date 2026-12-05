# -*- coding: utf-8 -*-
import sys, json, math
from collections import Counter
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r1852_exact.json'))
for tag in ['4_4','4_5','4_6']:
    r=D[tag]; d=r['d']; k=r['k']
    keys={}
    for it in r['detail']:
        c=Counter(it['q']); key=tuple(c.get(j,0) for j in range(d+1))
        keys.setdefault(key,[]).append(it['npf'])
    tot=math.factorial(2*k)//(2**k*math.factorial(k))  # (2k-1)!!
    print('=== d=4 k=%d total=%d'%(k,tot))
    rows=[(kk,v[0]) for kk,v in keys.items() if v[0]>0]
    for kk,v in sorted(rows):
        print('   qcounts(n0,n1,n2,n3,n4)=%s npf=%d ratio=%.6f  (=%s)'%(str(kk),v,v/tot,str(Fraction(v,tot))))
# try: does d=4 npf factor as product over j of f_j(n_j)?  print log npf grid
