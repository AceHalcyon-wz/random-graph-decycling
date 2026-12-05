# -*- coding: utf-8 -*-
# r1958_beta_final.py : 两侧 beta 的最终表（bootstrap errors）+ R_n 标定 + 1/n 拟合
import json,math,random
from math import comb,log,lgamma
def lfact(m): return lgamma(m+1.0)
def lp(n,d,k):
    dn=d*n; dm=d*(n-k); dk=d*k
    return dm*log(2.0)+lfact(dk)+lfact(dn//2)-lfact(k)-lfact(dn)
def bm(xs,B=800):
    rnd=random.Random(7); G=len(xs); ms=[]
    for _ in range(B):
        s=0.0
        for _ in range(G): s+=xs[rnd.randrange(G)]
        ms.append(s/G)
    ms.sort(); return sum(ms)/B, (ms[int(0.84*B)]-ms[int(0.16*B)])/2
cm={(r['n'],r['d']):r for r in json.load(open('logs/r1937_cm.json'))}
sb={(r['n'],r['d']):r for r in json.load(open('logs/r1956b_raw_simple.json'))}
rows=[]
for (n,d),s in sorted(sb.items()):
    if (n,d) not in cm: print('  skip CM-missing (n=%d,d=%d)'%(n,d)); continue
    c=cm[(n,d)]
    EXrCM=comb(n,s['k'])*math.exp(lp(n,d,s['k']))
    er,er_s=bm(s['raws']); ep,ep_s=bm(s['pfs'])
    mEXrCM,seCM=bm(c['Xs'])
    bsim=log(er/ep)/n; bsim_s=math.sqrt((er_s/er)**2+(ep_s/ep)**2)/n
    bann=(log(EXrCM)-log(mEXrCM))/n; bann_s=(seCM/mEXrCM)/n
    R=er/EXrCM; R_s=er_s/EXrCM
    rows.append(dict(n=n,d=d,k=s['k'],G=min(s['G'],c['G']),EXraw_sim=er,EXpf_sim=ep,EXraw_CM=EXrCM,EXpf_CM=mEXrCM,
        R=R,R_sem=R_s,beta_sim=bsim,beta_sim_sem=bsim_s,beta_ann=bann,beta_ann_sem=bann_s,
        diff=bann-bsim,diff_sem=math.sqrt(bsim_s**2+bann_s**2),
        h_sim=log(er)/n,h_pf_sim=log(ep)/n,h_ann=log(EXrCM)/n,h_pf_cm=log(mEXrCM)/n))
json.dump(rows,open('logs/r1958_beta_final.json','w'))
print('%2s %3s %4s %9s %9s %9s %9s %9s %9s %8s'%('d','n','G','b_sim','sem','b_ann','sem','diff','sem','R_n'))
for r in rows:
    print('%2d %3d %4d %9.4f %9.4f %9.4f %9.4f %+9.4f %9.4f %8.4f'%(r['d'],r['n'],r['G'],r['beta_sim'],r['beta_sim_sem'],
        r['beta_ann'],r['beta_ann_sem'],r['diff'],r['diff_sem'],r['R']))
print()
print('%2s %3s %8s %8s %8s %8s %8s'%('d','n','h_sim','h_pf_sim','h_ann','h_pf_cm','hpf_fit'))
for r in rows:
    print('%2d %3d %8.4f %8.4f %8.4f %8.4f %8.4f'%(r['d'],r['n'],r['h_sim'],r['h_pf_sim'],r['h_ann'],r['h_pf_cm'],0.1708+0.247/r['n']))
def fit(xs,ys):
    n=len(xs); sx=sum(xs); sy=sum(ys); sxx=sum(x*x for x in xs); sxy=sum(x*y for x,y in zip(xs,ys))
    b=(n*sxy-sx*sy)/(n*sxx-sx*sx); a=(sy-b*sx)/n
    rms=math.sqrt(sum((y-(a+b*x))**2 for x,y in zip(xs,ys))/n)
    return a,b,rms
print()
for d in (4,3):
    for key in ('beta_sim','beta_ann','R'):
        rs=[r for r in rows if r['d']==d]
        a,b,rms=fit([1.0/r['n'] for r in rs],[r[key] for r in rs])
        print('d=%d %-9s = %.4f %+.4f/n   rms %.4f'%(d,key,a,b,rms))
    rs=[r for r in rows if r['d']==d]
    print('   mean diff %+.4f (n=%d)'%(sum(r['diff'] for r in rs)/len(rs),len(rs)))
