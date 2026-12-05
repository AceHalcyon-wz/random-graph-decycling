
import json,sys,glob,math,os,re
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng=np.random.default_rng(4242)

def load(d):
    files={}
    for fn in sorted(glob.glob('logs/r1624a_far*.json')):
        try: rows=json.load(open(fn))
        except Exception: continue
        for row in rows:
            if row.get('d')!=d: continue
            n=row['n']; pg=row.get('pg')
            if not pg: continue
            files.setdefault(n,[]).append((np.array(pg['N'],float),np.array(pg['cnt'],float)))
    return files

def stats(d,minG=24):
    files=load(d); out=[]; rows=[]
    for n in sorted(files):
        N=np.concatenate([a for a,b in files[n]]); C=np.concatenate([b for a,b in files[n]])
        G=len(N)
        if G<minG: continue
        c1=C[:,0]; pfm=C[:,1]; an=N-C[:,2]; pf=c1+pfm
        def f(x):
            m=x.mean(); return (x**2).mean()/m**2-1
        e_pf=f(pf); e_c1=f(c1); e_pfm=f(pfm); e_raw=f(N); e_an=f(an)
        F1=float(c1.mean()/pf.mean()); F2=1-F1
        r1=(c1**2).mean()/c1.mean()**2; r2=(pfm**2).mean()/pfm.mean()**2
        R12=(c1*pfm).mean()/(c1.mean()*pfm.mean())
        own1=F1**2*(r1-1); own2=F2**2*(r2-1); cr=2*F1*F2*(R12-1)
        B=500; idx=rng.integers(0,G,(B,G)); pfv=pf[idx]; c1v=c1[idx]; pfmv=pfm[idx]
        ebs=(pfv**2).mean(1)/pfv.mean(1)**2-1
        se=float(np.std(ebs,ddof=1))
        rows.append(dict(n=n,G=G,EX=float(N.mean()),e_raw=e_raw,e_pf=e_pf,se_pf=se,e_c1=e_c1,e_pfm=e_pfm,e_an=e_an,
                         Cpf=e_pf*math.sqrt(n),C1=e_c1*math.sqrt(n),Can=e_an*math.sqrt(n),Cpfm=e_pfm*math.sqrt(n),
                         F1=F1,own1=float(own1),own2=float(own2),cr=float(cr),closure=float(e_pf-(own1+own2+cr)),
                         R12=float(R12),r1=float(r1),r2=float(r2)))
    return rows

res={}
for d in (4,3):
    rows=stats(d)
    res[d]=rows
    print('==== d=%d (G>=24) ===='%d)
    print(' n   G      EX      exc_pf   +-se      Cpf   | f1=c1/pf  own1      own2      cross12   clos    | C1     Cpfm')
    for r in rows:
        print('%2d %5d %9.1f %.6f %.6f %7.4f | %.4f %+8.5f %+8.5f %+8.5f %+6.1e | %6.3f %7.4f'%(
            r['n'],r['G'],r['EX'],r['e_pf'],r['se_pf'],r['Cpf'],r['F1'],r['own1'],r['own2'],r['cr'],r['closure'],r['C1'],r['Cpfm']))
json.dump(res,open('logs/r1626f_pfdec.json','w'),indent=1)

def wmean(rows,key):
    x=np.array([r[key] for r in rows]); s=np.array([r['se_pf']*math.sqrt(r['n']) for r in rows])
    w=1/s**2; m=(x*w).sum()/w.sum(); chi=((x-m)**2*w).sum()
    return float(m),float(math.sqrt(1/w.sum())),float(chi),len(x)-1
for d in (4,3):
    r4=[r for r in res[d]]
    if len(r4)<3: continue
    m,se,chi,dof=wmean(r4,'Cpf')
    print('d=%d weighted Cpf over %d pts: %.4f +- %.4f  chi2=%.1f/%d'%(d,len(r4),m,se,chi,dof))
    if d==4:
        sub=[r for r in r4 if r['n']<=39]; m2,se2,chi2,dof2=wmean(sub,'Cpf')
        sub2=[r for r in r4 if r['n']>=42]; m3,se3,chi3,dof3=wmean(sub2,'Cpf')
        print('   n<=39: %.4f+-%.4f chi2=%.1f/%d ; n>=42: %.4f+-%.4f chi2=%.1f/%d'%(m2,se2,chi2,dof2,m3,se3,chi3,dof3))
