import sys, json, time
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import exact_R, cnt_deg
cases=[(4,18),(4,21),(3,24),(4,24),(6,20),(5,24),(4,27),(3,28),(4,30)]
out=[]
for (d,n) in cases:
    t0=time.time()
    try:
        r=exact_R(d,n); r['sec']=time.time()-t0; out.append(r)
        json.dump(out,open('logs/r1673_exactR_big.json','w'),indent=1)
    except Exception as e:
        print('FAIL d=%d n=%d %r'%(d,n,e),flush=True)
    print('   -> %.1fs'%(time.time()-t0),flush=True)
print('done',flush=True)
