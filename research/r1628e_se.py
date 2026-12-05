import json,glob,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
D={}
for pat in ['logs/r1626g_n*.json','logs/r1627b_d4_n48s*.json','logs/r1627b_d4_n51s*.json']:
    for p in sorted(glob.glob(pat)):
        try: r=json.load(open(p))
        except Exception: continue
        if (r.get('d') or 4)!=4: continue
        D.setdefault(r['n'],[]).extend(r['rows'])
def fit(y,xs):
    G=len(y); M=np.column_stack([np.ones(G)]+list(xs))
    b,_,_,_=np.linalg.lstsq(M,y,rcond=None); yh=M@b
    ss=float(((y-yh)**2).sum()); tot=float(((y-y.mean())**2).sum())
    s2=ss/max(1,G-M.shape[1]); cov=s2*np.linalg.pinv(M.T@M); se=np.sqrt(np.diag(cov))
    return b,se,1-ss/tot
print('%-3s %5s %8s %8s %8s %8s %8s'%('n','G','b_T3','se_T3','b_const','R2','vr'))
for n in sorted(D):
    v=D[n]
    xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
    t3=np.array([r['T3'] for r in v],float); lraw=np.log(xr)
    b,se,R=fit(lraw,[t3]); print('%-3d %5d %8.5f %8.5f %8.4f %8.3f %8.5f'%(n,len(v),b[1],se[1],b[0],R,lraw.var(ddof=1)))
