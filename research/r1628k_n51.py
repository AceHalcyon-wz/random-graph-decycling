import json,glob,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rows=[]
for p in sorted(glob.glob('logs/r1627b_d4_n51s*.json')):
    rows.extend(json.load(open(p))['rows'])
print('G',len(rows))
xp=np.array([r['X_pf'] for r in rows],float); xr=np.array([r['X_raw'] for r in rows],float)
t3=np.array([r['T3'] for r in rows],float); t4=np.array([r['T4'] for r in rows],float); t5=np.array([r['T5'] for r in rows],float)
lraw=np.log(xr); lp=np.log(xp/xr); lpf=np.log(xp)
def fit(y,xs):
    G=len(y); M=np.column_stack([np.ones(G)]+list(xs)); b,_,_,_=np.linalg.lstsq(M,y,rcond=None); yh=M@b
    return b,1-float(((y-yh)**2).sum())/float(((y-y.mean())**2).sum())
bl,Rl=fit(lraw,[t3,t4,t5]); bp,Rp=fit(lp,[t3,t4,t5])
def pc(a,b,c):
    def res(y,x):
        M=np.column_stack([np.ones(len(x)),x]); bb,_,_,_=np.linalg.lstsq(M,y,rcond=None); return y-M@bb
    return float(np.corrcoef(res(a,c),res(b,c))[0,1])
print('raw T3 slope %.5f T4 %.5f T5 %.5f R2 %.3f'%(bl[1],bl[2],bl[3],Rl))
print('filt T3 %.5f T4 %.5f T5 %.5f R2 %.3f'%(bp[1],bp[2],bp[3],Rp))
print('corr(lp,T3)=%.3f corr(lp,T4)=%.3f corr(lp,T5)=%.3f'%(np.corrcoef(lp,t3)[0,1],np.corrcoef(lp,t4)[0,1],np.corrcoef(lp,t5)[0,1]))
print('partial lp~T4|T3 %.3f  lraw~T4|T3 %.3f  corr(T3,T4) %.3f'%(pc(lp,t4,t3),pc(lraw,t4,t3),np.corrcoef(t3,t4)[0,1]))
print('vr %.4f vp %.4f corr(raw,p) %.3f beta_p %.3f EXraw %.1f EXpf %.1f'%(
    lraw.var(ddof=1),lp.var(ddof=1),np.corrcoef(lraw,lp)[0,1],np.cov(lraw,lp)[0,1]/lraw.var(ddof=1),xr.mean(),xp.mean()))
print('exc_pf %.5f  Var(log) %.5f'%(xp.var(ddof=1)/xp.mean()**2, lpf.var(ddof=1)))
