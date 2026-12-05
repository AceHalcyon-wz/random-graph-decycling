
import json,sys,glob,math,os
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
# collect d=3 far files: logs/r1624a_far{N}d3.json
files={}
for fn in sorted(glob.glob('logs/r1624a_far*d3*.json')):
    base=os.path.basename(fn)
    try: n=int(base.replace('r1624a_far','').split('d3')[0])
    except Exception: continue
    files.setdefault(n,[]).append(fn)
print('found n:',sorted(files))
out={}
for n in sorted(files):
    Ns=[];Cs=[]
    for fn in files[n]:
        for row in json.load(open(fn)):
            if row.get('d')!=3 or row.get('n')!=n: continue
            pg=row['pg']; Ns.append(np.array(pg['N'],float)); Cs.append(np.array(pg['cnt'],float))
    if not Ns: continue
    N=np.concatenate(Ns); C=np.concatenate(Cs); G=len(N)
    X=[N, C[:,0], C[:,1], C[:,2], N-C[:,2]]
    E=[x.mean() for x in X]
    exc=lambda i: (X[i]**2).mean()/E[i]**2-1
    f=[E[i]/E[0] for i in range(5)]
    row=dict(n=n,G=G,EX=E[0],exc_raw=exc(0),exc_c1=exc(1),exc_pfm=exc(2),exc_an=exc(3),exc_pf=exc(4),
             f_an=f[3],f1_pf=f[1]/f[4],Cpf=exc(4)*math.sqrt(n),C1=exc(1)*math.sqrt(n),Can=exc(3)*math.sqrt(n))
    out[n]=row
    print('n=%2d G=%4d EX=%10.1f exc_raw=%.6f | c1 %.6f (C=%.3f) | pfm %.6f | an %.6f (Can=%.4f) | PF %.6f Cpf=%.4f Cpf*sqrtn=%.4f f_an=%.3f f1pf=%.3f'%(
        n,G,E[0],row['exc_raw'],row['exc_c1'],row['C1'],row['exc_pfm'],row['exc_an'],row['Can'],row['exc_pf'],row['Cpf'],row['Cpf']*math.sqrt(n),f[3],row['f1_pf']))
json.dump(out,open('logs/r1626d_d3pf.json','w'),indent=1)
# trend test for Cpf(d3): constant vs decay
ks=[n for n in out if out[n]['G']>=100]
if len(ks)>=3:
    xs=np.array([math.sqrt(n) for n in ks]); ys=np.array([out[n]['Cpf'] for n in ks])
    w=np.ones(len(xs))
    print('Cpf(d3) raw values', ['%d:%.4f'%(n,out[n]['Cpf']) for n in ks])
    # weighted mean and chi2 of constant
    m=(ys*w).sum()/w.sum(); chi=(((ys-m)**2)*w).sum()
    print('const mean Cpf=%.4f chi2=%.2f/%d'%(m,chi,len(ks)-1))
    # 1/sqrt(n) fit: exc_pf*sqrt(n) -> C + D/sqrt(n)
    A=np.vstack([np.ones(len(xs)),1/xs]).T
    coef,res,rank,sv=np.linalg.lstsq(A,ys,rcond=None)
    print('Cpf = C + D/n^0.5 : C=%.4f D=%.4f'%(coef[0],coef[1]))
