# -*- coding: utf-8 -*-
import sys, json, math
from collections import Counter
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r1854_exact_d3k7.json'))
r=D['3_7']; d=r['d']; k=r['k']
print('k',k,'nq',r['nq'],'nmatch',r['nmatch'],'ELD',r.get('ELD'))
keys={}
for it in r['detail']:
    c=Counter(it['q']); key=tuple(c.get(j,0) for j in range(d+1))
    keys.setdefault(key,[]).append(it['npf'])
tot=math.factorial(2*k)//(2**k*math.factorial(k))
print('total matchings',tot)
for kk,v in sorted(keys.items()):
    print('  qcounts(n0,n1,n2,n3)=',kk,'npf=',v[0],'ratio=',Fraction(v[0],tot) if v[0] else 0)
# exact u-law with weight
tot_w=Fraction(0); per=Counter()
for it in r['detail']:
    w=1
    for qa in it['q']: w*=math.comb(d,qa)
    wt=Fraction(w*it['npf']); tot_w+=wt
    for qa in it['q']: per[d-qa]+=wt/Fraction(k)
print('exact u-law:',{u:str(per[u]/tot_w) for u in sorted(per)}, {u:float(per[u]/tot_w) for u in sorted(per)})
print('closed form (k-1,2k-1,k-1)/(4k-3):',Fraction(k-1,4*k-3),Fraction(2*k-1,4*k-3))
