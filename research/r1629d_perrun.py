# r1629d_perrun.py : run-to-run scatter of the anatomy, one json file at a time
import json,glob,sys,os,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def decomp(rows):
    Xr=np.array([r['X_raw'] for r in rows],float); Xp=np.array([r['X_pf'] for r in rows],float)
    T=np.column_stack([[r['T3'] for r in rows],[r['T4'] for r in rows],[r['T5'] for r in rows]]).astype(float)
    ok=(Xr>1)&(Xp>=1); x=np.log(Xr[ok]); z=np.log(Xp[ok]/Xr[ok]); T=T[ok]
    A=np.column_stack([np.ones(len(x)),T])
    def fit(y):
        c,_,_,_=np.linalg.lstsq(A,y,rcond=None); return c[1:],y-A@c
    a,er=fit(x); b,ep=fit(z); xa=T@a; zb=T@b
    R2r=float(np.var(xa,ddof=1)/np.var(x,ddof=1)); R2p=float(np.var(zb,ddof=1)/np.var(z,ddof=1))
    cL=float(np.corrcoef(xa,zb)[0,1]); rE=float(np.corrcoef(er,ep)[0,1]); corr=float(np.corrcoef(x,z)[0,1])
    return dict(G=len(x),R2r=R2r,R2p=R2p,corrL=cL,rhoE=rE,corr=corr,kappa=1-abs(corr))
rows=[]
for p in sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_*.json')):
    try: d=json.load(open(p))
    except Exception: continue
    if not (isinstance(d,dict) and 'rows' in d and d['rows']): continue
    rows.append((os.path.basename(p),int(d['n']),3 if 'd3' in os.path.basename(p) else 4,d['rows']))
print('%-28s %2s %3s %5s %7s %7s %7s %7s'%('file','d','n','G','kappa','corrL','rhoE','R2p'))
for nm,n,dd,rs in rows:
    if len(rs)<12: continue
    t=decomp(rs)
    print('%-28s %2d %3d %5d %7.4f %7.4f %7.4f %7.4f'%(nm,dd,n,t['G'],t['kappa'],t['corrL'],t['rhoE'],t['R2p']))
