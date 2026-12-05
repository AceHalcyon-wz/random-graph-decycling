# r1627e_final.py : final T3-channel tables & fits (d=3 and d=4), writes logs/r1627_tokens.json
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def collect():
    paths=sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_d4_n48s*.json'))+sorted(glob.glob('logs/r1627b_d3_n*.json'))
    D={}
    for p in paths:
        try: r=json.load(open(p))
        except Exception: continue
        d=r.get('d') or (3 if '_d3_' in p else 4)
        D.setdefault((d,r['n']),[]).extend(r['rows'])
    return D

def fit_lin(y,x):
    G=len(y); X=np.column_stack([np.ones(G),x])
    b,_,_,_=np.linalg.lstsq(X,y,rcond=None); yh=X@b
    ss=((y-yh)**2).sum(); resid=math.sqrt(ss/max(1,G-2))
    se=resid/math.sqrt(max(1e-12,((x-x.mean())**2).sum()))
    R2=1-ss/((y-y.mean())**2).sum()
    return b[1],se,R2,resid

def wmean(vals,sds):
    w=1/np.array(sds,float)**2
    m=(w*np.array(vals,float)).sum()/w.sum()
    chi2=(w*(np.array(vals,float)-m)**2).sum()
    return m,math.sqrt(1/w.sum()),chi2,len(vals)-1

def main():
    D=collect()
    tab={}
    print('%-2s %3s %6s %10s %9s %9s %8s %8s %8s %7s %7s %8s %8s %8s %8s'%('d','n','G','EX_pf','exc_pf','Cpf','sd_log','corrT3','a','a_se','R2','T3mean','T3var','exc_T3','CT3'))
    for (d,n),rows in sorted(D.items()):
        xp=np.array([r['X_pf'] for r in rows],float)
        t3=np.array([r['T3'] for r in rows],float)
        lx=np.log(np.maximum(xp,1e-9)); G=len(rows)
        exc=xp.var(ddof=1)/xp.mean()**2
        a,se,R2,resid=fit_lin(lx,t3)
        t3v=t3.var(ddof=1)
        excT3=a*a*t3v
        tab[(d,n)]=dict(G=G,EX=xp.mean(),exc=float(exc),Cpf=float(exc*math.sqrt(n)),sd_log=float(lx.std(ddof=1)),
                        corr=float(np.corrcoef(lx,t3)[0,1]),a=float(a),a_se=float(se),R2=float(R2),
                        T3mean=float(t3.mean()),T3var=float(t3v),Fano=float(t3v/t3.mean()),
                        exc_T3=float(excT3),CT3=float(excT3*math.sqrt(n)),share=float(excT3/exc),resid_sd=float(resid))
        t=tab[(d,n)]
        print('%2d %3d %6d %10.1f %9.5f %9.4f %8.4f %8.3f %8.4f %8.5f %8.3f %7.3f %7.3f %8.5f %8.4f'%(
            d,n,G,t['EX'],t['exc'],t['Cpf'],t['sd_log'],t['corr'],t['a'],t['a_se'],t['R2'],t['T3mean'],t['T3var'],t['exc_T3'],t['CT3']))
    print()
    res={}
    for d in (3,4):
        ks=sorted([k for k in tab if k[0]==d],key=lambda k:k[1])
        pts=[(k[1],abs(tab[k]['a']),tab[k]['a_se'],tab[k]['CT3'],tab[k]['exc_T3'],tab[k]['Cpf'],tab[k]['T3var']) for k in ks]
        print('=== d=%d : exponent scan for a(n)=A n^-gamma ==='%d)
        for gam in (0.0,0.15,0.2,0.25,0.3,0.5):
            vals=[a*n**gam for n,a,se,ct,et,cp,tv in pts]
            m=sum(vals)/len(vals); sd=(sum((v-m)**2 for v in vals)/max(1,len(vals)-1))**0.5
            print('  gamma=%.2f  A=%.4f  sd=%.4f  rel=%.1f%%  vals=%s'%(gam,m,sd,100*sd/m,'/'.join('%.4f'%v for v in vals)))
        ns=np.array([p[0] for p in pts],float); As=np.array([p[1] for p in pts]); SEs=np.array([p[2] for p in pts])
        w=1/SEs**2
        X=np.column_stack([np.ones(len(ns)),np.log(ns)])
        Wm=np.diag(w); coef=np.linalg.solve(X.T@Wm@X,X.T@Wm@np.log(As))
        yh=X@coef; chi2=(w*(np.log(As)-yh)**2).sum()
        cov=np.linalg.inv(X.T@Wm@X); se_g=math.sqrt(cov[1,1])
        print('  joint weighted: A=%.4f  gamma=%.4f +- %.4f  chi2=%.2f/%d'%(math.exp(coef[0]),-coef[1],se_g,chi2,len(ns)-2))
        res['A_d%d'%d]=math.exp(coef[0]); res['gamma_d%d'%d]=-coef[1]; res['gamma_se_d%d'%d]=se_g
        # CT3 constant
        m,se,chi2,dof=wmean([p[3] for p in pts],[p[3]*0.10 for p in pts])
        print('  CT3 weighted (10%% per-point err): %.4f +- %.4f chi2=%.1f/%d'%(m,se,chi2,dof))
        res['CT3_d%d'%d]=m
        # exc_T3 level
        if d==4:
            print('  Cpf weighted: ')
            m2,se2,chi2b,dofb=wmean([p[5] for p in pts],[0.01*math.sqrt(p[0]) for p in pts])
            print('    %.4f +- %.4f chi2=%.1f/%d'%(m2,se2,chi2b,dofb))
            res['Cpf_d4']=m2
            res['Cres_d4']=m2-m
            print('    C_T3=%.4f  C_res=%.4f  share=%.3f'%(m,m2-m,m/m2))
        else:
            m2,se2,chi2b,dofb=wmean([p[4] for p in pts],[0.10*p[4] for p in pts])
            print('  exc_T3 constant(d3): %.5f   exc_pf mean: %.5f'%(m2,sum(p[4]/p[5]*p[4] for p in pts)/len(pts)))
            res['excT3_d3']=m2
        print()
    # predictions
    A4=res['A_d4']; g4=res['gamma_d4']
    for n in (48,51,54,57,60,72,84,100,150):
        a=A4*n**(-g4)
        print('predict d4 n=%3d : a=%.4f  var3=4.2 -> exc_pf~%.5f Cpf~%.4f'%(n,a,a*a*4.2,a*a*4.2*math.sqrt(n)))
    res['tab']={'%d_%d'%k:v for k,v in tab.items()}
    json.dump(res,open('logs/r1627_tokens.json','w'),indent=1)
    print('wrote logs/r1627_tokens.json')
main()
