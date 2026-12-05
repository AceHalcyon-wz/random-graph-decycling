import json,sys
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1983_carriers.json'))
BINS=rows[0]['BINS']; NB=len(BINS)
best={}
for thr in (0.03,0.05,0.09):
    mx={4:0,3:0}; arg=None
    for r in rows:
        EX1=r['EX1']; Y=r['Y']; S2b=r['S2b']
        for b in range(NB):
            sh=Y[b]/EX1
            if sh<thr or Y[b]<=0: continue
            rho=S2b[b]/(Y[b]**2)
            if rho>mx[r['d']]:
                mx[r['d']]=rho; arg=(r['n'],BINS[b][0],round(sh,3))
    print('share>=%.2f : d4 max rho=%.3f (n=%d,l=%d,share=%.3f)  d3 max rho=%.3f'%(thr,mx[4],arg[0],arg[1],arg[2],mx[3]))
