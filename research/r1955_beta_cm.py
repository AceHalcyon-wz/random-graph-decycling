# -*- coding: utf-8 -*-
# r1955_beta_cm.py : 退火侧过滤惩罚 beta_ann + 简单侧对照（bootstrap EX 误差）
import json,sys,random
from math import comb,lgamma,log,exp
sys.stdout.reconfigure(encoding='utf-8')
def lfact(m): return lgamma(m+1.0)
def lp(n,d,k):
    dn=d*n; dm=d*(n-k); dk=d*k
    return dm*log(2.0)+lfact(dk)+lfact(dn//2)-lfact(k)-lfact(dn)
def boot(xs,B=600):
    rnd=random.Random(11); G=len(xs); m=[]
    for _ in range(B):
        s=0.0
        for _ in range(G): s+=xs[rnd.randrange(G)]
        m.append(s/G)
    m.sort(); return m[int(0.16*B)], m[int(0.84*B)]
cm=json.load(open('logs/r1937_cm.json'))
sim={}
for fn in ('logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1939_kernel.json'):
    for r in json.load(open(fn)):
        if r.get('d',4)<=3 and 'Xs' in r and r['Xs']: sim[(r['n'],r['d'])]=r['Xs']
R={4:1.1875,3:1.2630}
out=[]
print('%2s %3s %4s %10s %12s %9s %9s %9s %9s'%('d','n','G','EXpfCM','sem','b_ann','sem_b','b_sim','diff'))
for r in cm:
    n,d,k=r['n'],r['d'],r['k']; xs=r.get('Xs') or []
    G=len(xs); excm=sum(xs)/G
    lo,hi=boot(xs)
    lraw=log(comb(n,k))+lp(n,d,k)
    bann=(lraw-log(excm))/n
    sb=(log(hi)-log(lo))/2/n
    exs=sim.get((n,d))
    bsim=None; ds=None
    lraws=lraw+log(R[d])
    if exs:
        exss=sum(exs)/len(exs); lo2,hi2=boot(exs)
        bsim=(lraws-log(exss))/n; ds=bsim-bann
    out.append(dict(n=n,d=d,k=k,G=G,EXpfCM=excm,EXrawCM=exp(lraw),beta_ann=bann,sem_ann=sb,
                    beta_sim=bsim,diff=ds))
    print('%2d %3d %4d %10.3f %12.3f %9.4f %9.4f %9s %9s'%(d,n,G,excm,excm,n and bann,sb,
        ('%9.4f'%bsim) if bsim else '    -',('%+9.4f'%ds) if ds is not None else '    -'))
json.dump(out,open('logs/r1955_beta_cm.json','w'))
print()
for d in (3,4):
    ds=[o['diff'] for o in out if o['d']==d and o['diff'] is not None]
    if ds: print('d=%d  b_sim-b_ann mean %+.4f  (n=%d)'%(d,sum(ds)/len(ds),len(ds)))
