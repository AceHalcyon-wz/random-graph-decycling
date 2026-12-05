# r1629c_diag.py : does a fourth covariate absorb the shared residual? (statistic-set sensitivity)
import json,glob,sys,os,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def load_sets():
    sets={}
    for p in sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_*.json')):
        try: d=json.load(open(p))
        except Exception: continue
        if not (isinstance(d,dict) and 'rows' in d and d['rows']): continue
        n=int(d['n']); dd=3 if 'd3' in os.path.basename(p) else 4
        sets.setdefault((dd,n),[]).extend(d['rows'])
    return sets

def decomp(rows,cols):
    Xr=np.array([r['X_raw'] for r in rows],float); Xp=np.array([r['X_pf'] for r in rows],float)
    allc={'T3':[r['T3'] for r in rows],'T4':[r['T4'] for r in rows],'T5':[r['T5'] for r in rows],
          'mu_e':[r['mu_e'] for r in rows],'sd_e':[r['sd_e'] for r in rows]}
    T=np.column_stack([allc[c] for c in cols]).astype(float)
    ok=(Xr>1)&(Xp>=1)
    x=np.log(Xr[ok]); z=np.log(Xp[ok]/Xr[ok]); T=T[ok]
    A=np.column_stack([np.ones(len(x)),T])
    def fit(y):
        coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
        return coef[1:],y-A@coef
    a,er=fit(x); b,ep=fit(z)
    xa=T@a; zb=T@b
    R2r=float(np.var(xa,ddof=1)/np.var(x,ddof=1)); R2p=float(np.var(zb,ddof=1)/np.var(z,ddof=1))
    cL=float(np.corrcoef(xa,zb)[0,1]); rE=float(np.corrcoef(er,ep)[0,1]) if np.std(er)>0 and np.std(ep)>0 else float('nan')
    corr=float(np.corrcoef(x,z)[0,1])
    al=math.sqrt(max(R2r,0)); ga=math.sqrt(max(R2p,0))
    A_=al*ga*cL; B_=math.sqrt(max(1-R2r,0)*max(1-R2p,0))*rE
    return dict(G=len(x),R2r=R2r,R2p=R2p,gap=R2r-R2p,corrL=cL,rhoE=rE,corr=corr,A=A_,B=B_,
                kappa=1-abs(corr),closure=abs(corr-(A_+B_)),
                kmin=1-(al*ga+math.sqrt(max(1-R2r,0)*max(1-R2p,0))),a=list(map(float,a)),b=list(map(float,b)))

def main():
    sets=load_sets()
    cols=[('T3','T4','T5'),('T3','T4','T5','sd_e'),('T3','T4','T5','mu_e','sd_e')]
    for (dd,n) in sorted(sets):
        rows=sets[(dd,n)]
        if len(rows)<40 or n<24: continue
        print('==== d=%d n=%d G=%d ===='%(dd,n,len(rows)))
        for cs in cols:
            d=decomp(rows,cs)
            print('  %-26s R2r=%.4f R2p=%.4f gap=%.4f corrL=%+.4f rhoE=%+.4f kappa=%.4f kmin=%.4f closure=%.0e'%(','.join(cs),d['R2r'],d['R2p'],d['gap'],d['corrL'],d['rhoE'],d['kappa'],d['kmin'],d['closure']))
            print('      a=%s'%('['+','.join('%+.4f'%t for t in d['a'])+']'))
            print('      b=%s'%('['+','.join('%+.4f'%t for t in d['b'])+']'))
if __name__=='__main__': main()
