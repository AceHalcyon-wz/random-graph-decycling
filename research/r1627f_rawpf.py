# r1627f_rawpf.py : compare T3 slopes for X_raw (independent m-sets) vs X_pf (unicyclic-complement)
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
D={}
for p in sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_d4_n48s*.json'))+sorted(glob.glob('logs/r1627b_d3_n*.json')):
    try: r=json.load(open(p))
    except Exception: continue
    d=r.get('d') or (3 if '_d3_' in p else 4)
    D.setdefault((d,r['n']),[]).extend(r['rows'])
def sl(y,x):
    G=len(y); X=np.column_stack([np.ones(G),x]); b=np.linalg.lstsq(X,y,rcond=None)[0]
    yh=X@b; resid=math.sqrt(((y-yh)**2).sum()/max(1,G-2)); se=resid/math.sqrt(((x-x.mean())**2).sum())
    return b[1],se
print('%2s %3s %6s %9s %9s %9s %9s %8s %8s'%('d','n','G','a_raw','se','a_pf','se','corr_ra','p_c1'))
for (d,n),rows in sorted(D.items()):
    t3=np.array([r['T3'] for r in rows],float)
    xr=np.log(np.maximum(np.array([r['X_raw'] for r in rows],float),1e-9))
    xp=np.log(np.maximum(np.array([r['X_pf'] for r in rows],float),1e-9))
    xc=np.log(np.maximum(np.array([r['X_c1'] for r in rows],float),1e-9))
    ar,sr=sl(xr,t3); ap,sp=sl(xp,t3)
    print('%2d %3d %6d %9.5f %9.5f %9.5f %9.5f %8.3f %8.3f'%(d,n,len(rows),ar,sr,ap,sp,np.corrcoef(xr,xp)[0,1],np.corrcoef(xc,t3)[0,1]))
