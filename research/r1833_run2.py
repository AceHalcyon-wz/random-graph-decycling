# -*- coding: utf-8 -*-
import sys, math, json, time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1831_rpf import run
Utab={(4,30):0.0809,(4,36):0.0420,(4,42):0.0221,(4,48):0.01155,(4,54):0.00611,(4,60):0.00330,
      (3,20):0.1900,(3,28):0.180125,(3,36):0.095115,(3,44):0.04967,(3,52):0.0253,(3,60):0.013325}
plan=[(4,30,40000),(4,36,40000),(4,42,40000),(4,48,40000),(4,54,40000),(4,60,40000),
      (3,20,15000),(3,28,15000),(3,36,15000),(3,44,15000),(3,52,15000),(3,60,15000)]
out=open('logs/r1833_rpf2.jsonl','w',encoding='utf-8'); t0=time.time()
for (d,n,target) in plan:
    num,den=(d//math.gcd(d,2*d-2)),((2*d-2)//math.gcd(d,2*d-2))
    if (num*n)%den: print('skip',d,n); continue
    k=num*n//den; U=Utab.get((d,n),0.01)
    nsamp=int(min(1.4e7, max(8000, target/max(U,1e-4))))
    rec=run(n,d,nsamp,seed=777+n*31+d)
    rec['Uref']=U; rec['t']=round(time.time()-t0,1)
    out.write(json.dumps(rec)+'\n'); out.flush()
    print(json.dumps(rec),'t=%.0f'%(time.time()-t0)); sys.stdout.flush()
out.close(); print('DONE')
