# r1627d_mediation.py : does the T3 channel act THROUGH the e(A) tail shift (mu_e)?
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

rows_by={}
for p in sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_d3_n*.json')):
    try: r=json.load(open(p))
    except Exception: continue
    d=r.get('d') or (3 if '_d3_' in p else 4)
    n=r['n']
    for row in r['rows']:
        rows_by.setdefault((d,n),[]).append(row)

print('=== correlation / mediation table ===')
hdr=['d','n','G','corrT3_mu','corr_mu_lx','a_T3','a_mu','a_T3|mu','share_mu','T3var','Var(lx)']
print(' '.join('%9s'%h for h in hdr))
out={}
for (d,n),rows in sorted(rows_by.items()):
    lx=np.log(np.maximum(np.array([r['X_pf'] for r in rows],float),1e-9))
    t3=np.array([r['T3'] for r in rows],float); t4=np.array([r['T4'] for r in rows],float)
    mu=np.array([r['mu_e'] for r in rows],float); sd=np.array([r['sd_e'] for r in rows],float)
    G=len(rows)
    def slope(y,x):
        X=np.column_stack([np.ones(G),x]); b=np.linalg.lstsq(X,y,rcond=None)[0]; return b[1]
    c_t3_mu=np.corrcoef(t3,mu)[0,1]; c_mu_lx=np.corrcoef(mu,lx)[0,1]
    a_t3=slope(lx,t3); a_mu=slope(lx,mu)
    # multiple regression lx ~ T3 + mu  -> a_T3|mu ; mediation share = 1 - a_T3|mu/a_t3
    X=np.column_stack([np.ones(G),t3,mu]); b=np.linalg.lstsq(X,lx,rcond=None)[0]
    a_t3g=b[1]
    share=1-a_t3g/a_t3 if abs(a_t3)>1e-12 else float('nan')
    V=lx.var(ddof=1)
    print('%9s %9s %9s %9.3f %9.3f %9.4f %9.4f %9.4f %9.3f %9.3f %9.4f'%(d,n,G,c_t3_mu,c_mu_lx,a_t3,a_mu,a_t3g,share,t3.var(ddof=1),V))
    out['%d_%d'%(d,n)]=dict(G=G,corr_t3_mu=float(c_t3_mu),corr_mu_lx=float(c_mu_lx),a_t3=float(a_t3),a_mu=float(a_mu),a_t3_given_mu=float(a_t3g),medshare=float(share),T3var=float(t3.var(ddof=1)),varlx=float(V),
        mu_mean=float(mu.mean()),mu_sd=float(mu.std(ddof=1)))
json.dump(out,open('logs/r1627d_mediation.json','w'))
print('wrote logs/r1627d_mediation.json')
