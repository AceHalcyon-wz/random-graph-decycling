# r1628b_split2.py : fixed regressions + covariance anatomy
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
    b,_,_,_=np.linalg.lstsq(M,y,rcond=None)
    yh=M@b; ss=float(((y-yh)**2).sum()); tot=float(((y-y.mean())**2).sum())
    s2=ss/max(1,G-M.shape[1]); cov=s2*np.linalg.pinv(M.T@M); se=np.sqrt(np.diag(cov))
    return b,se,1-ss/tot

def main():
    D=collect(); rows={}
    for (d,n),v in sorted(D.items()):
        xp=np.array([r['X_pf'] for r in v],float); xr=np.array([r['X_raw'] for r in v],float)
        t3=np.array([r['T3'] for r in v],float); t4=np.array([r['T4'] for r in v],float)
        t5=np.array([r['T5'] for r in v],float); mu=np.array([r['mu_e'] for r in v],float)
        G=len(v); lpf=np.log(xp); lraw=np.log(xr); lp=lpf-lraw
        vr=lraw.var(ddof=1); vp=lp.var(ddof=1); cov=float(np.cov(lraw,lp)[0,1])
        vtot=lpf.var(ddof=1)
        b1,s1,R1=fit(lpf,[t3]); b2,s2,R2=fit(lraw,[t3]); b3,s3,R3=fit(lp,[t3])
        b4,s4,R4=fit(lp,[t3,t4,t5,mu]); b5,s5,R5=fit(lraw,[t3,t4,t5,mu])
        rows[(d,n)]=dict(n=n,d=d,G=G,EXpf=float(xp.mean()),EXraw=float(xr.mean()),
            exc=float(xp.var(ddof=1)/xp.mean()**2),vtot=float(vtot),vr=float(vr),vp=float(vp),cov=cov,
            corr=float(np.corrcoef(lraw,lp)[0,1]),sh_r=float(vr/vtot),sh_p=float(vp/vtot),sh_c=float(2*cov/vtot),
            a_pf=float(b1[1]),a_pf_se=float(s1[1]),R2_pf=float(R1),
            a_raw=float(b2[1]),a_raw_se=float(s2[1]),R2_raw=float(R2),
            a_p=float(b3[1]),a_p_se=float(s3[1]),R2_p=float(R3),
            a_pm=float(b4[1]),R2_pm=float(R4),a_rawm=float(b5[1]),R2_rawm=float(R5),
            corr_lp_t3=float(np.corrcoef(lp,t3)[0,1]),corr_lraw_t3=float(np.corrcoef(lraw,t3)[0,1]))
    print('%-2s %-3s %5s %8s %7s %7s %7s %7s %7s %7s %7s %7s %7s'%('d','n','G','exc','v_lpf','v_raw','v_p','2cov','corr','sh_raw','sh_p','sh_c','sqrtn v_p'))
    for (d,n),r in sorted(rows.items()):
        print('%-2d %-3d %5d %8.5f %7.5f %7.5f %7.5f %7.5f %7.4f %7.3f %7.3f %7.3f %7.4f'%(
            d,n,r['G'],r['exc'],r['vtot'],r['vr'],r['vp'],2*r['cov'],r['corr'],r['sh_r'],r['sh_p'],r['sh_c'],math.sqrt(n)*r['vp']))
    print()
    print('%-2s %-3s | %7s %6s | %7s %6s | %8s %7s %6s | %8s %6s'%('d','n','a_pf','R2pf','a_raw','R2raw','a_filter','R2filt','corrT3','a_rawm','R2rawm'))
    for (d,n),r in sorted(rows.items()):
        print('%-2d %-3d | %7.5f %6.3f | %7.5f %6.3f | %8.5f %7.3f %6.3f | %8.5f %6.3f'%(
            d,n,-r['a_pf'],r['R2_pf'],-r['a_raw'],r['R2_raw'],-r['a_p'],r['R2_p'],r['corr_lp_t3'],-r['a_rawm'],r['R2_rawm']))
    # platforms
    for d in (4,3):
        ks=[k for k in rows if k[0]==d and rows[k]['G']>=150]
        if not ks: continue
        v=[math.sqrt(k[1])*rows[k]['vp'] for k in ks]
        print('d=%d  sqrt(n)*Var(log p) = '%d + '/'.join('%.4f'%x for x in v) + '   mean %.4f sd %.4f'%(np.mean(v),np.std(v,ddof=1)))
        vr=[rows[k]['vr'] for k in ks]; print('      Var(log raw) = '+'/'.join('%.4f'%x for x in vr)+'  mean %.4f'%np.mean(vr))
        cr=[rows[k]['corr'] for k in ks]; print('      corr(raw,p)  = '+'/'.join('%+.3f'%x for x in cr))
    json.dump({'%d_%d'%k:v for k,v in rows.items()},open('logs/r1628b_split.json','w'),indent=1)
main()
