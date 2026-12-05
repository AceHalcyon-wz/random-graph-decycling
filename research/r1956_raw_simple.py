# -*- coding: utf-8 -*-
# r1956_raw_simple.py : 简单图侧 EX_raw 与 EX_pf 的配对测量（同种子重放 r1934 的图），给出 beta_sim 直接测值
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(12,4,3000,41012),(15,4,2500,41015),(18,4,2000,41018),(21,4,1500,41021),
     (12,3,2000,51012),(16,3,1200,51016),(20,3,800,51020)]
out=[]
for (n,d,G,seed) in PTS:
    rng=Rng(seed); k=n*d//(2*d-2)
    t0=time.time(); sraw=0; spf=0; cnt=0
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        sraw+=Xr; spf+=len(pfm); cnt+=1
    EXr=sraw/cnt; EXp=spf/cnt
    beta=(EXr/EXp); import math
    res=dict(n=n,d=d,k=k,G=cnt,seed=seed,EXraw=EXr,EXpf=EXp,beta_sim=math.log(beta)/n,ratio_raw=EXr/EXp,secs=time.time()-t0)
    out.append(res)
    print('n=%2d d=%d G=%4d k=%2d EXraw=%9.2f EXpf=%9.2f beta_sim=%.4f  %5.0fs'%(n,d,cnt,k,EXr,EXp,res['beta_sim'],res['secs']))
json.dump(out,open('logs/r1956_raw_simple.json','w'))
print('DONE')
