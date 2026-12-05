# r1628c_extra.py : thinning test + elasticity + filter covariates
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def collect():
    D={}
    for pat in ['logs/r1626g_n*.json','logs/r1627b_d4_n48s*.json','logs/r1627b_d4_n51s*.json','logs/r1627b_d3_n*.json']:
        for p in sorted(glob.glob(pat)):
            try: r=json.load(open(p))
            except Exception: continue
            d=r.get('d') or (3 if '_d3_' in p else 4)
            D.setdefault((d,r['n']),[]).extend(r['rows'])
    return D
D=collect(); out={}
print('%-2s %-3s %5s %10s %10s %8s %8s %9s %8s %8s'%('d','n','G','EX_raw','EX_pf','q','v_lp','binom','ratio','beta_p'))
for (d,n),v in sorted(D.items()):
    xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
    lp=np.log(xp/xr); lraw=np.log(xr)
    q=float(xp.mean()/xr.mean()); vp=float(lp.var(ddof=1))
    bino=float((1-q)/(q*xr.mean()))
    beta=float(np.cov(lraw,lp)[0,1]/lraw.var(ddof=1))
    print('%-2d %-3d %5d %10.1f %10.1f %8.4f %8.5f %8.5f %9.1f %8.4f'%(d,n,len(v),xr.mean(),xp.mean(),q,vp,bino,vp/bino,beta))
    r0=v[0]; keys=[k for k in ('T3','T4','T5','mu_e','sd_e') if k in r0]
    cors={}
    for k in keys:
        x=np.array([r[k] for r in v],float)
        cors[k]=float(np.corrcoef(lp,x)[0,1])
    out['%d_%d'%(d,n)]=dict(n=n,d=d,G=len(v),EXraw=float(xr.mean()),EXpf=float(xp.mean()),q=q,vlp=vp,
                            bino=bino,ratio=vp/bino,beta=beta,corrs=cors,keys=keys)
print()
for k in sorted(out,key=lambda s:(int(s.split('_')[0]),int(s.split('_')[1]))):
    o=out[k]
    print('d=%d n=%d  corr(log p, .) : '%(o['d'],o['n'])+'  '.join('%s=%+.3f'%(kk,o['corrs'][kk]) for kk in o['keys']))
json.dump(out,open('logs/r1628c_extra.json','w'),indent=1)
