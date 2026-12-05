# -*- coding: utf-8 -*-
# r1960_beta_test.py : 检验 r1959 的零自由参数预言 beta_pred(30)=0.0629、(36)=0.0694（d=4）、beta_pred(32)=0.0517（d=3）
import json,sys,time,math
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(30,4,200,41030),(36,4,60,41036),(32,3,60,41032)]
out=[]
for (n,d,G,seed) in PTS:
    rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
    raws=[]; pfs=[]; cnt=0
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        raws.append(Xr); pfs.append(len(pfm)); cnt+=1
        if cnt%20==0: print('  n=%d %d/%d  %5.0fs'%(n,cnt,G,time.time()-t0),flush=True)
    EXr=sum(raws)/cnt; EXp=sum(pfs)/cnt
    res=dict(n=n,d=d,k=k,G=cnt,seed=seed,EXraw=EXr,EXpf=EXp,beta_sim=math.log(EXr/EXp)/n,raws=raws,pfs=pfs,secs=time.time()-t0)
    out.append(res)
    print('n=%2d d=%d G=%3d EXraw=%10.2f EXpf=%10.2f beta_sim=%.4f %5.0fs'%(n,d,cnt,EXr,EXp,res['beta_sim'],res['secs']),flush=True)
json.dump(out,open('logs/r1960_beta_test.json','w'))
print('DONE')
