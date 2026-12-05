import sys, json, time
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import exact_R
cases=[(4,27),(4,30),(4,33),(3,28),(3,32),(5,24),(6,20)]
out=[]
for (d,n) in cases:
    t0=time.time()
    try:
        r=exact_R(d,n); r['sec']=time.time()-t0; out.append(r)
        json.dump(out,open('logs/r1675_exactR_big2.json','w'),indent=1)
    except Exception as e:
        print('FAIL d=%d n=%d %r'%(d,n,e),flush=True)
    print('   -> %.1fs'%(time.time()-t0),flush=True)
print('done',flush=True)
