# -*- coding: utf-8 -*-
import json, math
from math import log, comb
pts=json.load(open('logs/r1983_carriers.json',encoding='utf-8'))
print('npts',len(pts))
for p in pts[:18]:
    print(p['n'],p['d'],p['k'],p['G'],'EX1 %.3f'%p['EX1'])
# per-n slope
print('\n== slope of ln E Y_l vs l ==')
rows=[]
for p in pts:
    n,d,k=p['n'],p['d'],p['k']
    xs=[3+b for b in range(len(p['Y'])) if p['Y'][b]>=0.5]
    ys=[log(p['Y'][b]) for b in range(len(p['Y'])) if p['Y'][b]>=0.5]
    if len(xs)<3: continue
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
    b1=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
    b0=my-b1*mx
    rms=math.sqrt(sum((y-(b0+b1*x))**2 for x,y in zip(xs,ys))/len(xs))
    rows.append((n,d,k,b1,b0,rms,len(xs),xs[0],xs[-1]))
    print('n=%2d d=%d k=%2d slope %+.4f  rms %.3f  l=%d..%d  np=%d'%(n,d,k,b1,rms,xs[0],xs[-1],len(xs)))
for d in (3,4):
    v=[r[3] for r in rows if r[1]==d]
    print('d=%d mean slope %+.4f sd %.4f  ln(d-1)=%.4f'%(d,sum(v)/len(v),(sum((x-sum(v)/len(v))**2 for x in v)/(len(v)-1))**0.5, log(d-1)))
