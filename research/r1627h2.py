import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def load_any(f):
    d=json.load(open(f))
    if isinstance(d,list): return d
    return [d]
for n in (24,28,32):
    tot=[]
    for f in sorted(glob.glob('logs/r1624a_far%dd3*.json'%n)):
        for blk in load_any(f):
            if blk.get('n')!=n: continue
            pg=blk.get('pg')
            if pg is None: continue
            N=np.array(pg['N'],float); cnt=np.array(pg['cnt'],float)
            xpf=cnt[:,0]+cnt[:,1]
            print('  n=%d %-34s G=%4d EXpf=%9.1f exc_pf=%.5f  min=%.0f med=%.0f'%(n,f.split('/')[-1],len(xpf),xpf.mean(),xpf.var(ddof=1)/xpf.mean()**2,xpf.min(),np.median(xpf)))
            tot.append(xpf)
    if tot:
        X=np.concatenate(tot)
        print('  POOLED n=%d G=%d EXpf=%.1f exc_pf=%.5f'%(n,len(X),X.mean(),X.var(ddof=1)/X.mean()**2))
p=json.load(open('logs/r1627b_d3_n28.json'))
xp=np.array([r['X_pf'] for r in p['rows']],float)
print('probe n=28 G=%d min=%.0f q01=%.0f med=%.0f mean=%.1f exc=%.5f'%(len(xp),xp.min(),np.quantile(xp,0.01),np.median(xp),xp.mean(),xp.var(ddof=1)/xp.mean()**2))
