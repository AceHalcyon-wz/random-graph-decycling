# -*- coding: utf-8 -*-
import sys, math, json, time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1831_rpf import run
# exact/asymptotic U_n for choosing sample sizes
def alpha(d):
    g=math.gcd(d,2*d-2); return d//g,(2*d-2)//g
Utab={(4,12):0.4894,(4,15):0.3668,(4,18):0.2749,(4,21):0.2030,(4,24):0.1492,(4,27):0.1103,
      (4,30):0.0799,(4,36):0.0424,(4,42):0.0223,(4,45):0.0162,(4,48):0.0118,(4,54):0.0064,(4,60):0.0033,
      (3,12):0.60895,(3,16):0.3399,(3,20):0.1900,(3,24):0.1450,(3,28):0.180125,(3,32):0.1400,
      (3,36):0.095115,(3,40):0.0750,(3,44):0.04964,(3,48):0.0400,(3,52):0.0253,(3,60):0.013325}
plan=[(4,n) for n in (12,15,18,21,24,27,30,36,42,45,48,54,60)]+[(3,n) for n in (16,20,28,36,44,52,60)]
out=open('logs/r1831_rpf.jsonl','w',encoding='utf-8')
t0=time.time()
for (d,n) in plan:
    num,den=alpha(d)
    if (num*n)%den: 
        print('skip',d,n); continue
    k=num*n//den
    U=Utab.get((d,n),0.01)
    target=6000
    nsamp=int(min(2.5e6,max(8000,target/max(U,1e-4))))
    rec=run(n,d,nsamp,seed=12345+n*13+d)
    rec['Uref']=U; rec['t']=round(time.time()-t0,1)
    out.write(json.dumps(rec)+'\n'); out.flush()
    print(json.dumps({kk:(round(vv,5) if isinstance(vv,float) else vv) for kk,vv in rec.items()}),'t=%.0f'%(time.time()-t0))
    sys.stdout.flush()
out.close()
print('DONE')
