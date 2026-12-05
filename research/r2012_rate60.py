# -*- coding: utf-8 -*-
# r2012_rate60.py : 简单图 pf 一阶矩的 n=51..60 延展（一致估计器：同一 scan_pf）
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
PTS=[(51,4,10,41051),(54,4,8,41054),(57,4,6,41057),(60,4,5,41060)]
out=[]
if __import__('os').path.exists('logs/r2012_rate60.json'):
    out=json.load(open('logs/r2012_rate60.json'))
done={(r['n'],r['G']) for r in out}
for (n,d,G,seed) in PTS:
    if (n,G) in done: continue
    rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
    rows=[]
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None:
            continue
        Xr,pfm=scan_pf(n,d,e,k)
        rows.append((Xr,len(pfm)))
        print('  n=%d gi=%d Xraw=%d Xpf=%d %.1fs'%(n,gi,Xr,len(pfm),time.time()-t0),flush=True)
    m=len(rows)
    if m==0: continue
    EXr=sum(r[0] for r in rows)/m; EX=sum(r[1] for r in rows)/m
    row=dict(n=n,d=d,k=k,G=m,EXraw=EXr,EXpf=EX,lnraw=__import__('math').log(EXr) if EXr>0 else None,
             lnpf=__import__('math').log(EX) if EX>0 else None,pairs=rows,secs=time.time()-t0)
    out.append(row); json.dump(out,open('logs/r2012_rate60.json','w'))
    print('N=%2d G=%2d EXraw=%10.1f EXpf=%9.2f %.0fs'%(n,m,EXr,EX,row['secs']),flush=True)
print('DONE')
