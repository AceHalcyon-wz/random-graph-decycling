# -*- coding: utf-8 -*-
import json,sys
from math import comb
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1930_olap.json',encoding='utf-8'))
for e in D:
    n,d,k=e['n'],e['d'],e['k']; EX=e['EX']
    if (n,d) not in [(30,4),(24,4)]: continue
    M={int(s):v for s,v in e['M'].items()}; w={int(s):v for s,v in e['w'].items()}
    print('=== n',n,'d',d,'k',k,'EX',round(EX,2))
    print(' s   M_s        w_s        p=M/w      M-w        mass_frac')
    tots=sum(M.values())
    for s in sorted(M):
        print('%3d %10.6f %11.3e %9.3f %10.6f %8.4f'%(s,M[s],w.get(s,0),M[s]/w[s] if w.get(s) else float('nan'),M[s]-w.get(s,0),M[s]/tots))
