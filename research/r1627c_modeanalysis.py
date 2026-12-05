# r1627c_modeanalysis.py : T3-channel analysis for pf-count fluctuations (d=3 and d=4).
# reads probe jsons (per-graph rows: X_raw,X_pf,X_c1,T3,T4,T5) written by r1626g_mode.py / r1627b_mode_d.py
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def load(paths):
    out={}
    for p in paths:
        try: r=json.load(open(p))
        except Exception: continue
        d=r.get('d') or (3 if '_d3_' in p else 4)
        out.setdefault((d,r['n']),[]).append(r)
    return out

def stats(rows):
    y=np.array([math.log(max(r['X_pf'],1e-9)) for r in rows],float)
    t3=np.array([r['T3'] for r in rows],float)
    t4=np.array([r['T4'] for r in rows],float)
    t5=np.array([r['T5'] for r in rows],float)
    xr=np.array([r['X_raw'] for r in rows],float)
    xp=np.array([r['X_pf'] for r in rows],float)
    G=len(y)
    res={}
    res['G']=G; res['EX_raw']=xr.mean(); res['EX_pf']=xp.mean()
    res['exc_pf']=xp.var(ddof=1)/xp.mean()**2
    res['sd_log']=y.std(ddof=1)
    res['T3mean']=t3.mean(); res['T3var']=t3.var(ddof=1); res['T4mean']=t4.mean(); res['T5mean']=t5.mean()
    for nm,v in (('T3',t3),('T4',t4),('T5',t5)):
        res['corr_'+nm]=float(np.corrcoef(y,v)[0,1])
    # regression log X_pf ~ const + a*T3  (also + b*T4)
    A=np.column_stack([np.ones(G),t3])
    coef,resid,*_=np.linalg.lstsq(A,y,rcond=None)
    yh=A@coef; ss=((y-yh)**2).sum(); tot=((y-y.mean())**2).sum()
    a=coef[1]; resid_sd=math.sqrt(ss/max(1,G-2))
    res['a']=float(a); res['a_se']=float(resid_sd/math.sqrt(max(1e-9,((t3-t3.mean())**2).sum())))
    res['R2']=float(1-ss/tot) if tot>0 else 0.0
    res['resid_sd']=resid_sd
    res['T3share']=float((a*a*res['T3var'])/(res['sd_log']**2)) if res['sd_log']>0 else 0.0
    res['exc_T3']=float(a*a*res['T3var'])
    A2=np.column_stack([np.ones(G),t3,t4])
    coef2,*_=np.linalg.lstsq(A2,y,rcond=None)
    yh2=A2@coef2; ss2=((y-yh2)**2).sum()
    res['a2_T3']=float(coef2[1]); res['a2_T4']=float(coef2[2]); res['R2_34']=float(1-ss2/tot) if tot>0 else 0.0
    return res

def main():
    d4=sorted(glob.glob('logs/r1626g_n*.json'))
    d3=sorted(glob.glob('logs/r1627b_d3_n*.json'))
    D=load(d4+d3)
    print('=== per-(d,n) T3-channel table ===')
    print(' '.join(['%2s'%'d','%3s'%'n','%6s'%'G','%10s'%'EX_raw','%9s'%'exc_pf','%9s'%'sd_log','%8s'%'a','%9s'%'a_se','%8s'%'R2','%7s'%'T3var','%7s'%'T3sh','%8s'%'exc_T3','%8s'%'Cpf','%9s'%'a*n^.25']))
    tab={}
    for (d,n),rs in sorted(D.items()):
        rows=[r for rr in rs for r in rr['rows']]
        s=stats(rows); s['d']=d; s['n']=n; tab[(d,n)]=s
        print('%2d %3d %6d %10.2f %9.5f %9.4f %8.4f %9.5f %8.3f %7.3f %7.3f %8.4f %8.4f %8.4f'%(
            d,n,s['G'],s['EX_raw'],s['exc_pf'],s['sd_log'],s['a'],s['a_se'],s['R2'],s['T3var'],s['T3share'],s['exc_T3'],
            s['exc_pf']*math.sqrt(n), s['a']*n**0.25))
    print()
    print('=== a(n)* n^gamma consistency ===')
    for d in (3,4):
        pts=[(tab[k]['n'],-tab[k]['a'],tab[k]['a_se']) for k in tab if k[0]==d]
        pts.sort()
        if len(pts)<2: continue
        for gam in (0.0,0.2,0.25,0.3,1/3,0.5):
            vals=[a*n**gam for n,a,se in pts]
            m=sum(vals)/len(vals); sd=(sum((v-m)**2 for v in vals)/max(1,len(vals)-1))**0.5
            print('d=%d gamma=%.3f  mean=%.4f  sd=%.4f  rel=%.1f%%  vals=%s'%(d,gam,m,sd,100*sd/m,'/'.join('%.4f'%v for v in vals)))
        # weighted log-log fit  log a = log A - gamma log n
        ns=np.array([p[0] for p in pts],float); As=np.array([p[1] for p in pts]); SEs=np.array([p[2] for p in pts])
        w=1/SEs**2
        X=np.column_stack([np.ones(len(ns)),np.log(ns)])
        Wm=np.diag(w)
        coef=np.linalg.solve(X.T@Wm@X, X.T@Wm@np.log(As))
        yh=X@coef; chi2=(w*(np.log(As)-yh)**2).sum()
        print('d=%d joint: A=%.4f  gamma=%.4f  chi2=%.2f/%d   -> A*n^-1/4 @n=12:%.4f'%(d,math.exp(coef[0]),-coef[1],chi2,len(ns)-2,math.exp(coef[0])*12**-0.25))
        print()
    json.dump({'%d_%d'%k:v for k,v in tab.items()},open('logs/r1627c_mode.json','w'))
    print('wrote logs/r1627c_mode.json')

main()
