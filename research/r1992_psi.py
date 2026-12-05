# -*- coding: utf-8 -*-
import json, math
from math import log, comb
pts=json.load(open('logs/r1983_carriers.json',encoding='utf-8'))
print('=== psi = E Y_l * (2l)/(d-1)^l / C(n-l,k-l) ===')
tab=[]
for p in pts:
    n,d,k=p['n'],p['d'],p['k']
    for b in range(len(p['Y'])):
        l=3+b; Y=p['Y'][b]
        if Y<0.5: continue
        s=k-l
        if s<0 or s>n-l: continue
        psi=Y*(2*l)/((d-1)**l)/comb(n-l,s)
        tab.append((n,d,s,l,log(psi)))
# group by d, print per n sequences in s
for d in (4,3):
    print('\n--- d=%d ---'%d)
    byn={}
    for n,dd,s,l,v in tab:
        if dd==d: byn.setdefault(n,[]).append((s,l,v))
    for n in sorted(byn):
        seq=sorted(byn[n])
        print('n=%2d  '%n + '  '.join('s%d:%+.3f'%(s,v) for s,l,v in seq))
