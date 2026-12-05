import json,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
for f,nm in (('logs/r1627b_d3_n28.json','d3 n=28 probe'),('logs/r1627b_d3_n24.json','d3 n=24 probe'),('logs/r1626g_n42.json','d4 n=42 probe')):
    p=json.load(open(f)); xp=np.array([r['X_pf'] for r in p['rows']],float)
    G=len(xp); print('%s G=%d  exc=%.5f  sd/mean=%.4f'%(nm,G,xp.var(ddof=1)/xp.mean()**2,xp.std(ddof=1)/xp.mean()))
    nb=8; sz=G//nb; vals=[]
    for i in range(nb):
        c=xp[i*sz:(i+1)*sz]
        vals.append(c.var(ddof=1)/c.mean()**2)
    print('   chunk exc:', ' '.join('%.4f'%v for v in vals))
    print('   chunk mean exc=%.5f  sd=%.5f  (rel %.0f%%)'%(np.mean(vals),np.std(vals,ddof=1),100*np.std(vals,ddof=1)/np.mean(vals)))
    # median-based robust
    print('   median %.1f  mean %.1f  q05 %.0f q95 %.0f  min %.0f'%(np.median(xp),xp.mean(),np.quantile(xp,0.05),np.quantile(xp,0.95),xp.min()))
