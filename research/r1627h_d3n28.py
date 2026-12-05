import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
# d=3 n=28: compare probe (G=400) vs far runs
p=json.load(open('logs/r1627b_d3_n28.json'))
xp=np.array([r['X_pf'] for r in p['rows']],float)
print('probe n=28 G=%d EX=%.1f exc=%.5f'%(len(xp),xp.mean(),xp.var(ddof=1)/xp.mean()**2))
print('  top10 X_pf:',np.sort(xp)[-10:])
print('  median %.1f  mean %.1f  q99 %.1f'%(np.median(xp),xp.mean(),np.quantile(xp,0.99)))
for f in sorted(glob.glob('logs/r1624a_far28d3*.json'))+sorted(glob.glob('logs/r1624a_far*d3*.json')):
    try: d=json.load(open(f))
    except Exception: continue
    if d.get('n')!=28: continue
    N=np.array(d['pg']['N'],float)
    print('  %-40s G=%4d EX=%9.1f exc=%.5f'%(f.split('/')[-1],len(N),N.mean(),N.var(ddof=1)/N.mean()**2))
# also pooled
files=[f for f in glob.glob('logs/r1624a_far28d3*.json')]
if files:
    Ns=np.concatenate([np.array(json.load(open(f))['pg']['N'],float) for f in files])
    print('pooled far n=28 G=%d EX=%.1f exc=%.5f'%(len(Ns),Ns.mean(),Ns.var(ddof=1)/Ns.mean()**2))
