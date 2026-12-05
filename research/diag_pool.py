import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def rows_from(pat):
    out=[]
    for p in sorted(glob.glob(pat)):
        d=json.load(open(p)); runs=d if isinstance(d,list) else [d]
        for run in runs:
            if isinstance(run,dict) and 'rows' in run: out.extend(run['rows'])
    return out
def stat(rows,tag):
    T3=np.array([r['T3'] for r in rows],float); T4=np.array([r['T4'] for r in rows],float); T5=np.array([r['T5'] for r in rows],float)
    Xr=np.array([r['X_raw'] for r in rows],float); Xp=np.array([r['X_pf'] for r in rows],float)
    print(tag,'G',len(rows),'T3 %.2f+-%.2f  T4 %.2f+-%.2f  T5 %.2f+-%.2f  Xraw %.1f  Xpf %.1f'%(
        T3.mean(),T3.std(),T4.mean(),T4.std(),T5.mean(),T5.std(),Xr.mean(),Xp.mean()))
    return T3,T4,T5,Xr,Xp
def r2of(rows):
    Xr=np.array([r['X_raw'] for r in rows],float); Xp=np.array([r['X_pf'] for r in rows],float)
    ok=(Xr>1)&(Xp>=1)
    x=np.log(Xr[ok])
    T=np.column_stack([[r['T3'] for r in rows],[r['T4'] for r in rows],[r['T5'] for r in rows]]).astype(float)[ok]
    A=np.column_stack([np.ones(len(x)),T])
    c,_,_,_=np.linalg.lstsq(A,x,rcond=None); pred=A@c
    return 1-np.var(x-pred,ddof=1)/np.var(x,ddof=1), len(x)
h=rows_from('logs/r1631b_d4_n24s*.json')
p=rows_from('logs/r1626g_n24.json')
stat(h,'hi  n=24'); stat(p,'probe n=24')
print('R2 hi  %.4f (G=%d)'%r2of(h)); print('R2 probe %.4f (G=%d)'%r2of(p))
stat(h+p,'both n=24')
print('R2 both %.4f (G=%d)'%r2of(h+p))
# also n=36
h2=rows_from('logs/r1631b_d4_n36s*.json'); p2=rows_from('logs/r1626g_n36.json')
stat(h2,'hi  n=36'); stat(p2,'probe n=36')
print('R2 hi  %.4f'%r2of(h2)[0],' probe %.4f'%r2of(p2)[0],' both %.4f'%r2of(h2+p2)[0])
