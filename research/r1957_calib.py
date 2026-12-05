# -*- coding: utf-8 -*-
import json,math
from math import comb,log,lgamma
def lfact(m): return lgamma(m+1.0)
def lp(n,d,k):
    dn=d*n; dm=d*(n-k); dk=d*k
    return dm*log(2.0)+lfact(dk)+lfact(dn//2)-lfact(k)-lfact(dn)
cm={}
for r in json.load(open('logs/r1937_cm.json')):
    if r['n']*r['d']%2==0: cm[(r['n'],r['d'])]=r
sim={}
for fn in ('logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1939_kernel.json','logs/r1945_prof.json'):
    try: data=json.load(open(fn))
    except Exception: continue
    for r in data:
        if 'Xs' in r and r['Xs']: sim[(r['n'],r['d'])]=r
print('CM points:',sorted(cm))
print('simple Xs points:',sorted(sim))
# r1956 simple raw means
s1956={}
for r in json.load(open('logs/r1956_raw_simple.json')):
    s1956[(r['n'],r['d'])]=r
print()
print('%2s %3s %8s %8s %8s %8s %8s'%('d','n','EXr_sim','EXr_CM','R_n','beta_sim','beta_ann'))
rows=[]
for d in (4,3):
    for n in sorted({k[0] for k in s1956 if k[1]==d}):
        s=s1956.get((n,d)); c=cm.get((n,d))
        if not s or not c: print('   missing',d,n); continue
        EXrCM=comb(n,s['k'])*math.exp(lp(n,d,s['k']))
        R=s['EXraw']/EXrCM
        bann=(log(EXrCM)-log(c['EX']))/n
        rows.append(dict(d=d,n=n,R=R,beta_sim=s['beta_sim'],beta_ann=bann,h_sim=log(s['EXraw'])/n,h_pf_sim=log(s['EXpf'])/n,h_ann=log(EXrCM)/n,h_pf_cm=log(c['EX'])/n))
        print('%2d %3d %8.2f %8.2f %8.4f %8.4f %8.4f'%(d,n,s['EXraw'],EXrCM,R,s['beta_sim'],bann))
json.dump(rows,open('logs/r1956_calib.json','w'))
def fit(xs,ys):
    n=len(xs); sx=sum(xs); sy=sum(ys); sxx=sum(x*x for x in xs); sxy=sum(x*y for x,y in zip(xs,ys))
    b=(n*sxy-sx*sy)/(n*sxx-sx*sx); a=(sy-b*sx)/n
    rms=math.sqrt(sum((y-(a+b*x))**2 for x,y in zip(xs,ys))/n)
    return a,b,rms
print()
for d in (4,3):
    rs=[r for r in rows if r['d']==d]
    xs=[1.0/r['n'] for r in rs]
    a,b,rms=fit(xs,[r['beta_sim'] for r in rs]); print('d=%d beta_sim = %.4f + %.4f/n   rms %.4f'%(d,a,b,rms))
    a,b,rms=fit(xs,[r['beta_ann'] for r in rs]); print('d=%d beta_ann = %.4f + %.4f/n   rms %.4f'%(d,a,b,rms))
    print('  diff (ann-sim): ',' '.join('%+.4f'%(r['beta_ann']-r['beta_sim']) for r in rs))
    R=[r['R'] for r in rs]; print('  R_n: ',' '.join('%.4f'%x for x in R),' mean %.4f'%(sum(R)/len(R)))
# decomposition vs R1676 h_pf fit
print()
print('d4: h_pf_fit(n)=0.1708+0.247/n ; h_inf=0.287682')
for r in [r for r in rows if r['d']==4]:
    hp=0.1708+0.247/r['n']
    print(' n=%2d h=%.4f hpf=%.4f beta=%.4f | fit hpf=%.4f resid=%+.4f'%(r['n'],r['h_sim'],r['h_pf_sim'],r['beta_sim'],hp,r['h_pf_sim']-hp))
