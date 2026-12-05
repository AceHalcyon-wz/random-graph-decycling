# -*- coding: utf-8 -*-
import sys, json, math
from collections import Counter
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r1852_exact.json'))
for tag in ['4_4','4_5','4_6','3_3','3_4','3_5','3_6']:
    r=D[tag]; d=r['d']; k=r['k']
    keys={}
    for it in r['detail']:
        c=Counter(it['q']); key=tuple(c.get(j,0) for j in range(d+1))
        keys.setdefault(key,[]).append(it['npf'])
    pos={kk:v[0] for kk,v in keys.items() if v[0]>0}
    print('d=%d k=%d distinct-countvecs=%d (npf>0: %d)'%(d,k,len(keys),len(pos)))
    if d==3:
        for kk in sorted(pos): print('   n(q0,q1,q2,q3)=',kk,'npf',pos[kk])
