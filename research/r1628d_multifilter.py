# r1628d_multifilter.py : multivariate layer fits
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
def fit(y,xs):
    G=len(y); M=np.column_stack([np.ones(G)]+list(xs))
    b,_,_,_=np.linalg.lstsq(M,y,rcond=None); yh=M@b
    ss=float(((y-yh)**2).sum()); tot=float(((y-y.mean())**2).sum())
    s2=ss/max(1,G-M.shape[1]); cov=s2*np.linalg.pinv(M.T@M); se=np.sqrt(np.diag(cov))
    return b,se,1-ss/tot
D=collect()
print('%-2s %-3s %5s | %8s %8s %8s %6s | %8s %8s %8s %6s'%('d','n','G','b_T3','b_T4','b_T5','R2','r_T3','r_T4','r_T5','R2'))
for (d,n),v in sorted(D.items()):
    xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
    t3=np.array([r['T3'] for r in v],float); t4=np.array([r['T4'] for r in v],float); t5=np.array([r['T5'] for r in v],float)
    lraw=np.log(xr); lp=np.log(xp/xr)
    bl,sl,Rl=fit(lraw,[t3,t4,t5]); bp,sp,Rp=fit(lp,[t3,t4,t5])
    print('%-2d %-3d %5d | %8.5f %8.5f %8.5f %6.3f | %8.5f %8.5f %8.5f %6.3f'%(
        d,n,len(v),-bl[1],-bl[2],-bl[3],Rl,-bp[1],-bp[2],-bp[3],Rp))
# ratio of slopes T4/T3 for filter layer
print()
for (d,n),v in sorted(D.items()):
    if d!=4: continue
    xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
    t3=np.array([r['T3'] for r in v],float); t4=np.array([r['T4'] for r in v],float); t5=np.array([r['T5'] for r in v],float)
    lp=np.log(xp/xr)
    bp,sp,Rp=fit(lp,[t3,t4,t5])
    print('d=4 n=%d filter slopes: T3=%+.5f T4=%+.5f T5=%+.5f R2=%.3f'%(n,bp[1],bp[2],bp[3],Rp))
