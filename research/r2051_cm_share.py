# -*- coding: utf-8 -*-
"""R1696 (a): per-length filter factor f_l = E Y_l^simple / E Y_l^CM at 18 points."""
import sys, json, math
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2005_cmformula_fixed import EX_l
S=json.load(open('logs/r1983_carriers.json'))
out=[]
for rec in S:
    n,d,k=rec['n'],rec['d'],rec['k']
    cm=[EX_l(d,n,L) for L in range(3,k+1)]
    sm=rec['Y'][:max(0,k-2)]
    rows=[]
    for j,(c,s) in enumerate(zip(cm,sm)):
        L=3+j
        rows.append((L,c,s,(s/c if c>1e-12 else 0.0)))
    tot_cm=sum(cm); tot_sm=sum(sm)
    out.append(dict(n=n,d=d,k=k,tot_cm=tot_cm,tot_sm=tot_sm,rows=rows))
    print('d=%d n=%2d k=%2d  EX1_sm=%9.3f  EX1_cm=%11.3f  ratio=%.4f'%(d,n,k,tot_sm,tot_cm,tot_sm/tot_cm))
    print('   l : '+' '.join('%6d'%r[0] for r in rows))
    print('   sm: '+' '.join('%6.2f'%r[2] for r in rows if r[2]>0))
    print('   cm: '+' '.join('%6.3f'%r[1] for r in rows))
    print('   f : '+' '.join('%6.3f'%r[3] for r in rows if r[3]>0))
json.dump(out,open('logs/r2051_cm_share.json','w'))
