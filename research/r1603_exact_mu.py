import sys, json, time
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1684_exactR2 import R_of
out={}
for d,n in [(4,12),(4,15),(4,18),(4,21),(3,12),(3,16),(3,20)]:
    t0=time.time()
    r=R_of(d,n)
    r['wall']=time.time()-t0
    out['%d_%d'%(d,n)]=r
    print(json.dumps({'d':d,'n':n,'Es':r['Es'],'Ecm':r['Ecm'],'R':r['R'],'wall':r['wall']},ensure_ascii=False),flush=True)
json.dump(out,open('logs/r1603_exact_mu.json','w'),indent=1)