import json,sys,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
m3=json.load(open('logs/r1655_m3ext.json'))
Rp=json.load(open('logs/r1656_resp.json'))

def wls(x,y,se):
    x=np.asarray(x,float);y=np.asarray(y,float);se=np.asarray(se,float)
    w=1.0/se**2
    X=np.column_stack([np.ones(len(x)),x])
    W=np.diag(w)
    beta=np.linalg.solve(X.T@W@X, X.T@W@y)
    resid=y-X@beta
    chi2=float(np.sum((resid/se)**2))
    cov=np.linalg.inv(X.T@W@X)
    return beta, np.sqrt(np.diag(cov)), chi2

print('== B (E3 curvature) ==')
for key in sorted(m3, key=lambda k:(int(k.split('_')[0]), int(k.split('_')[1]))):
    r=m3[key]
    print(' d=%d n=%2d G=%4d B=%+.5f resid=%.1e R2=%.6f E3range=%.3f logsLope=%+.4f' % (
        r['d'],r['n'],r['G'],r['B'],r['E3_resid'],r['E3_r2'],r['E3_range'],r['bp_log_pf']))

def bfit(d):
    ks=[k for k in m3 if m3[k]['d']==d]
    ks.sort(key=lambda k:m3[k]['n'])
    n=[m3[k]['n'] for k in ks]; B=[m3[k]['B'] for k in ks]
    beta,sd,chi2=wls(np.log(n),np.log(B),[1e-3]*len(n))
    return beta,sd,chi2,n,B
for d in (4,3):
    beta,sd,chi2,n,B=bfit(d)
    print(' d=%d B ~ n^{%+.3f+-%.3f} (chi2 %.1f/%d) n=%s' % (d,beta[1],sd[1],chi2,len(n)-2,n))

print('== ladder ==')
for d in ('4','3'):
    seq=Rp[d]
    print(' d=%s'%d)
    for r in seq:
        print('   n=%3d G=%4d st=%3d c3=%+.4f+-%.4f raw=%+.4f filt=%+.4f | pf3=%+.4f raw3=%+.4f filt3=%+.4f | |c3|sn=%.3f' % (
            r['n'],r['G'],r['steps'],r['pf'],r['pf_se'],r['raw'],r['p'],r['pf3'],r['raw3'],r['p3'],abs(r['pf'])*math.sqrt(r['n'])))
    n=np.array([r['n'] for r in seq],float); c3=np.array([abs(r['pf']) for r in seq]); se=np.array([r['pf_se'] for r in seq])
    beta,sd,chi2=wls(np.log(n),np.log(c3),se/c3)
    print('   |c3| ~ n^{%+.3f+-%.3f} (chi2 %.1f/%d)' % (beta[1],sd[1],chi2,len(n)-2))
    A=beta[0]
    print('   |c3|*sqrt(n):', ' '.join('%.3f'%v for v in c3*np.sqrt(n)), ' mean %.3f sd %.3f'%(float(np.mean(c3*np.sqrt(n))),float(np.std(c3*np.sqrt(n),ddof=1))))
    raw=np.array([r['raw'] for r in seq]); rawsd=np.array([r['raw_se'] for r in seq])
    print('   raw: mean %+.4f sd %.4f range %+.4f..%+.4f'%(float(raw.mean()),float(raw.std(ddof=1)),raw.min(),raw.max()))
    filt=np.array([r['p'] for r in seq]); fse=np.array([r['p_se'] for r in seq])
    betaf,sdf,chi2f=wls(np.log(n),np.log(np.abs(filt)),fse/np.abs(filt))
    print('   filt ~ n^{%+.3f+-%.3f} (chi2 %.1f/%d); filt3: %s'%(betaf[1],sdf[1],chi2f,len(n)-2,' '.join('%+.4f'%r['p3'] for r in seq)))
    print('   pf3: %s'%(' '.join('%+.4f'%r['pf3'] for r in seq)))
