# -*- coding: utf-8 -*-
import sys, json, math
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r1852_exact.json'))
for tag in ['3_4','4_4']:
    r=D[tag]; d=r['d']; k=r['k']
    print('=== d=%d k=%d nq=%d'%(d,k,len(r['detail'])))
    bad=0
    for it in r['detail']:
        cnt=Counter(it['q'])
        n=[cnt.get(j,0) for j in range(d+1)]
        # relation check in q-space: sum j*n_j = 2k, sum n = k
        s1=sum(n); s2=sum(j*n[j] for j in range(d+1))
        if s1!=k or s2!=2*k: bad+=1
        if d==3:
            ok=(n[3]==n[1]+2*n[0])
            if not ok: print('  relation violation',it['q'],n)
    print('  rows with sum-violations',bad)
    # does count vector determine npf?
    m={}
    for it in r['detail']:
        cnt=Counter(it['q']); key=tuple(cnt.get(j,0) for j in range(d+1))
        m.setdefault(key,set()).add(it['npf'])
    multi={kk:v for kk,v in m.items() if len(v)>1}
    print('  distinct count-vectors',len(m),'with multiple npf',len(multi))
    if multi:
        for kk,v in list(multi.items())[:5]: print('   ',kk,sorted(v)[:6])
    if d==3:
        print('  (n0,n1,n2,n3)->npf samples:')
        for kk,v in sorted(m.items())[:12]: print('   ',kk,sorted(v)[:4])
