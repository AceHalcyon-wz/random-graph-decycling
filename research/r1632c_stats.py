# r1632c_stats.py : hidden-variable hunt for the residual coherence rho_eps
# base regressors T=(T3,T4,T5); candidates C=(T6,K4,BF,lam2,lamn)
import json,glob,math,sys,os
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def load():
    by={}
    for p in sorted(glob.glob('logs/r1632b_d4_n*.json')):
        try: runs=json.load(open(p))
        except Exception: continue
        for run in runs:
            if isinstance(run,dict) and 'rows' in run:
                by.setdefault(int(run['n']),[]).extend(run['rows'])
    return by

def reg(X,y):
    A=np.column_stack([np.ones(len(y))]+[X[:,j] for j in range(X.shape[1])])
    coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
    return coef[1:],coef[0],y-A@coef

def r2(y,pred): return 1-float(np.var(y-pred,ddof=1))/float(np.var(y,ddof=1))

def block(rows, cands):
    Xr=np.array([r['X_raw'] for r in rows],float)
    Xp=np.array([r['X_pf'] for r in rows],float)
    ok=(Xr>1)&(Xp>=1)
    Xr=Xr[ok]; Xp=Xp[ok]; R=[r for r,k in zip(rows,ok) if k]
    base=np.column_stack([[r['T3'] for r in R],[r['T4'] for r in R],[r['T5'] for r in R]]).astype(float)
    ext=np.column_stack([[r[c] for r in R] for c in cands]).astype(float) if cands else np.zeros((len(R),0))
    x=np.log(Xr); z=np.log(Xp/Xr)
    ab,a0,er=reg(base,x); bb,b0,ep=reg(base,z)
    out=dict(G=len(x),rhoE=float(np.corrcoef(er,ep)[0,1]),
             R2r=r2(x,base@ab+a0),R2p=r2(z,base@bb+b0))
    # extended regression: base + candidates
    XF=np.column_stack([base,ext])
    af,af0,erf=reg(XF,x); bf,bf0,epf=reg(XF,z)
    out.update(rhoE_ext=float(np.corrcoef(erf,epf)[0,1]),R2r_ext=r2(x,XF@af+af0),R2p_ext=r2(z,XF@bf+bf0),
               kappa_base=1-abs(float(np.corrcoef(x,z)[0,1])),kappa_ext=1-abs(float(np.corrcoef(x,z)[0,1])))
    for j,c in enumerate(cands):
        out['c_'+c]=[float(np.corrcoef(er,ext[:,j])[0,1]), float(np.corrcoef(ep,ext[:,j])[0,1])]
    return out

by=load()
cands=['T6','K4','BF','lam2','lamn']
print('n | G | rhoE base | rhoE ext | R2r base->ext | R2p base->ext | partial corr with residuals (raw,filter)')
res={}
for n in sorted(by):
    rows=by[n]
    if len(rows)<50: continue
    b=block(rows,cands)
    res[n]=b
    pc='  '.join('%s:%+.2f/%+.2f'%(c,b['c_'+c][0],b['c_'+c][1]) for c in cands)
    print('%2d | %4d | %+.3f | %+.3f | %.3f->%.3f | %.3f->%.3f | %s'%(
        n,b['G'],b['rhoE'],b['rhoE_ext'],b['R2r'],b['R2r_ext'],b['R2p'],b['R2p_ext'],pc))
json.dump({str(k):v for k,v in res.items()},open('logs/r1632c_stats.json','w'))

# also: single-candidate increments, to see which one carries the missing coherence
print()
print('single-candidate increments (n, candidate, dR2r, dR2p, rhoE change)')
inc={}
for n in sorted(res):
    rows=by[n]
    if len(rows)<50: continue
    b0=block(rows,[])
    inc[n]={}
    for c in cands:
        b1=block(rows,[c])
        inc[n][c]=[b1['R2r_ext']-b0['R2r'],b1['R2p_ext']-b0['R2p'],b0['rhoE'],b1['rhoE_ext']]
        print('  n=%2d %-5s dR2r %+.4f dR2p %+.4f rhoE %+.3f -> %+.3f'%(
            n,c,b1['R2r_ext']-b0['R2r'],b1['R2p_ext']-b0['R2p'],b0['rhoE'],b1['rhoE_ext']))
json.dump({str(k):v for k,v in inc.items()},open('logs/r1632c_inc.json','w'))