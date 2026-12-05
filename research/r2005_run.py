# -*- coding: utf-8 -*-
import sys, json, math
sys.path.insert(0,'research')
from r2005_cmformula_fixed import EX_l
out={}
for d in (3,4):
    ns=[12,15,18,21,24,27,30] if d==4 else [8,12,16,20,24,28,32]
    for n in ns:
        k=n*d//(2*d-2)
        per=[EX_l(d,n,L) for L in range(1,k+1)]
        out['%d_%d'%(n,d)]={'k':k,'per':per,'single':sum(per)}
        print('d=%d n=%2d k=%2d single=%.4f (L1 %.4f L2 %.4f L>=3 %.4f)'%(d,n,k,sum(per),per[0],per[1],sum(per[2:])))
json.dump(out,open('logs/r2005_cmformula.json','w'))
for d in (4,3):
    ns=[12,15,18,21,24,27,30] if d==4 else [8,12,16,20,24,28,32]
    print('d=%d ln(single)/n:'%d, ' '.join('n%d:%.4f'%(n,math.log(out['%d_%d'%(n,d)]['single'])/n) for n in ns))
    print('d=%d ln(L>=3)/n:'%d, ' '.join('n%d:%.4f'%(n,math.log(sum(out['%d_%d'%(n,d)]['per'][2:]))/n) for n in ns))
