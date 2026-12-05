
import json,sys,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
d4=json.load(open('logs/r1626f_pfdec.json'))['4']
d3=json.load(open('logs/r1626f_pfdec.json'))['3']
sq=lambda n:1/np.sqrt(n); one=lambda n:np.ones_like(n); inv=lambda n:1/n; invq=lambda n:1/n**1.5
def fit(rows,models,label):
    n=np.array([r['n'] for r in rows],float); y=np.array([r['e_pf'] for r in rows],float)
    s=np.array([r['se_pf'] for r in rows],float)
    print('--- %s : %d pts n=%d..%d  weighted mean exc=%.5f'%(label,len(rows),n.min(),n.max(),(y/s**2).sum()/(1/s**2).sum()))
    for name,basis in models:
        A=np.column_stack([f(n) for _,f in basis])
        w=1/s**2
        beta,_,_,_=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)
        r=y-A@beta; chi=((r/s)**2).sum()
        cov=np.linalg.inv(A.T@(A*w[:,None])); se=np.sqrt(np.diag(cov))
        print('   %-22s '%name+' '.join('%s=%+.5f+-%.5f'%(nm,b,e) for (nm,_),b,e in zip(basis,beta,se))
              +'   chi2=%.2f/%d'%(chi,len(n)-len(beta)))
for rows,lab in ((d4,'d=4 exc_pf'),(d3,'d=3 exc_pf')):
    fit(rows,[('A/sqrt(n)',[('A',sq)]),('B + A/sqrt(n)',[('B',one),('A',sq)]),('A/n',[('A',inv)]),('A/sqrt(n)+C/n',[('A',sq),('C',inv)])],lab)
