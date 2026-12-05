# r1627g_covariates.py : full covariate correlation table (Pearson + Spearman), robustness
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
D={}
for p in sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_d4_n48s*.json'))+sorted(glob.glob('logs/r1627b_d3_n*.json')):
    try: r=json.load(open(p))
    except Exception: continue
    d=r.get('d') or (3 if '_d3_' in p else 4)
    D.setdefault((d,r['n']),[]).extend(r['rows'])
def rank(x):
    order=np.argsort(x,kind='mergesort'); rx=np.empty(len(x)); rx[order]=np.arange(len(x)); return rx
def sp(a,b): return float(np.corrcoef(rank(a),rank(b))[0,1])
print('%2s %3s %6s | %7s %7s %7s | %7s %7s | %7s %7s'%('d','n','G','T3pear','T3spear','R2T3','T4pear','mu_pear','anomT3','c1T3'))
for (d,n),rows in sorted(D.items()):
    t3=np.array([r['T3'] for r in rows],float); t4=np.array([r['T4'] for r in rows],float)
    mu=np.array([r['mu_e'] for r in rows],float)
    xp=np.log(np.maximum(np.array([r['X_pf'] for r in rows],float),1e-9))
    G=len(rows)
    X=np.column_stack([np.ones(G),t3]); b=np.linalg.lstsq(X,xp,rcond=None)[0]; yh=X@b
    R2=1-((xp-yh)**2).sum()/((xp-xp.mean())**2).sum()
    anom=np.array([r['X_raw']-r['X_pf'] for r in rows],float)
    la=np.log(np.maximum(anom,1e-9)); 
    lc=np.log(np.maximum(np.array([r['X_c1'] for r in rows],float),1e-9))
    print('%2d %3d %6d | %7.3f %7.3f %7.3f | %7.3f %7.3f | %7.3f %7.3f'%(d,n,G,
        np.corrcoef(xp,t3)[0,1],sp(xp,t3),R2,np.corrcoef(xp,t4)[0,1],np.corrcoef(xp,mu)[0,1],
        np.corrcoef(la,t3)[0,1] if anom.min()>0 else float('nan'), np.corrcoef(lc,t3)[0,1]))
