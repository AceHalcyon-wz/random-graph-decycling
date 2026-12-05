import sys, json, random, math, time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1664_piP1 import measure
res=[json.load(open('logs/r1664_piP1.json'))]
for (d,n,G) in [(5,16,3000000),(5,24,3000000),(4,12,2000000)]:
    t0=time.time(); r=measure(d,n,G,seed=555+n); r['seconds']=time.time()-t0
    res.append(r)
    print('d=%d n=%2d G=%d pi=%.6f+-%.6f P1=%.6f+-%.6f R=%.4f+-%.4f  %.0fs'%(
        d,n,G,r['pi'],r['se_pi'],r['P1'],r['se_P1'],r['R'],r['se_R'],r['seconds']))
    sys.stdout.flush()
json.dump(res,open('logs/r1668_piP1_big.json','w'),indent=1)
