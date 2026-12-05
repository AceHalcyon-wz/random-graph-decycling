# r1628a_split.py : per-graph two-channel decomposition log X_pf = log X_raw + log p_G
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def collect():
    D={}
    pats=['logs/r1626g_n*.json','logs/r1627b_d4_n48s*.json','logs/r1627b_d4_n51s*.json','logs/r1627b_d3_n*.json']
    for pat in pats:
        for p in sorted(glob.glob(pat)):
            try: r=json.load(open(p))
            except Exception: continue
            d=r.get('d') or (3 if '_d3_' in p else 4)
            D.setdefault((d,r['n']),[]).extend(r['rows'])
    return D

def fit(y,X,names):
    G=len(y); M=np.column_stack([np.ones(G)]+X)
    b,res,rank,sv=np.linalg.lstsq(M,y,rcond=None)
    yh=M@b; ss=((y-yh)**2).sum(); tot=((y-y.mean())**2).sum()
    R2=1-ss/tot; resid=math.sqrt(ss/max(1,G-M.shape[1]))
    # se via (X'X)^-1
    s2=ss/max(1,G-M.shape[1]); cov=s2*np.linalg.pinv(M.T@M); se=np.sqrt(np.diag(cov))
    return b,se,R2

def main():
    D=collect(); out={}
    rows={}
    for (d,n),v in sorted(D.items()):
        xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
        t3=np.array([r['T3'] for r in v],float); t4=np.array([r['T4'] for r in v],float)
        t5=np.array([r['T5'] for r in v],float); mu=np.array([r['mu_e'] for r in v],float)
        G=len(v)
        lpf=np.log(xp); lraw=np.log(xr); lp=lpf-lraw
        vpf=lpf.var(ddof=1); vraw=lraw.var(ddof=1); vp=lp.var(ddof=1)
        cv=float(np.cov(lraw,lp)[0,1]); corr=float(np.corrcoef(lraw,lp)[0,1])
        # regressions
        b1,se1,R2_1=fit(lpf,t3[:,None],['t3'])
        b2,se2,R2_2=fit(lraw,t3[:,None],['t3'])
        b3,se3,R2_3=fit(lp,t3[:,None],['t3'])
        b4,se4,R2_4=fit(lp,[t3,t4,t5,mu],['t3','t4','t5','mu'])
        sel={'n':n,'d':d,'G':G,'EXpf':float(xp.mean()),'EXraw':float(xr.mean()),
             'exc_pf':float(xp.var(ddof=1)/xp.mean()**2),
             'v_lpf':float(vpf),'v_lraw':float(vraw),'v_lp':float(vp),'cov':cv,'corr':corr,
             'sumcheck':float(vraw+vp+2*cv),
             'a_pf':float(b1[1]),'a_pf_se':float(se1[1]),'R2_pf':float(R2_1),
             'a_raw':float(b2[1]),'R2_raw':float(R2_2),
             'a_p':float(b3[1]),'a_p_se':float(se3[1]),'R2_p':float(R2_3),
             'a_p_multi':float(b4[1]),'R2_p_multi':float(R2_4),
             'corr_lp_t3':float(np.corrcoef(lp,t3)[0,1]),
             'corr_lp_t4':float(np.corrcoef(lp,t4)[0,1]),
             'corr_lp_mu':float(np.corrcoef(lp,mu)[0,1])}
        rows[(d,n)]=sel
    print('%-3s %-3s %5s %9s %8s %8s %8s %8s %8s %6s | %7s %6s %7s %6s | %8s'%(
        'd','n','G','EXpf','v_lpf','v_lraw','v_lp','sqrt(n)vp','corr','sumok','a_pf','R2pf','a_p','R2p','a_p_mult'))
    for (d,n),s2 in sorted(rows.items()):
        print('%-3d %-3d %5d %9.1f %8.5f %8.5f %8.4f %8.5f %8.5f %6s | %7.5f %6.3f %7.5f %6.3f | %8.5f'%(
            d,n,s2['G'],s2['EXpf'],s2['v_lpf'],s2['v_lraw'],s2['v_lp'],math.sqrt(n)*s2['v_lp'],
            s2['corr'],'ok' if abs(s2['sumcheck']-s2['v_lpf'])<1e-9 else 'BAD',
            s2['a_pf'],s2['R2_pf'],s2['a_p'],s2['R2_p'],s2['a_p_multi']))
    # sqrt(n)*v_lp platform test
    for d in (4,3):
        ks=[k for k in rows if k[0]==d]
        ks=[k for k in ks if rows[k]['G']>=150]
        if len(ks)<3: continue
        vals=[rows[k]['v_lp']*math.sqrt(k[1]) for k in ks]
        print('d=%d sqrt(n)*Var(log p): '%d + '/'.join('%.4f'%v for v in vals) + '  mean %.4f sd %.4f'%(np.mean(vals),np.std(vals,ddof=1)))
        vals2=[rows[k]['v_lraw'] for k in ks]; print('   Var(log X_raw): '+'/'.join('%.4f'%v for v in vals2))
    json.dump({'%d_%d'%k:v for k,v in rows.items()},open('logs/r1628a_split.json','w'),indent=1)
main()
