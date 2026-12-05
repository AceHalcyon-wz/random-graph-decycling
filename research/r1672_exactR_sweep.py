import sys, json, time
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import exact_R, cnt_deg, cross_count
cases=[(3,8),(4,6),(5,8),(6,10),(3,12),(4,9),(3,16),(4,12),(6,15),(5,16),(4,15),(3,20),(6,20),(4,18),(5,24)]
out=[]
for (d,n) in cases:
    t0=time.time()
    try:
        r=exact_R(d,n)
        r['sec']=time.time()-t0
        out.append(r)
        json.dump(out,open('logs/r1672_exactR_sweep.json','w'),indent=1)
    except Exception as e:
        print('FAIL d=%d n=%d %r'%(d,n,e),flush=True)
    print('   -> %.1fs total'%(time.time()-t0),flush=True)
print('done',flush=True)
