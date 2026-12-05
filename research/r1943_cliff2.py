# -*- coding: utf-8 -*-
# r1943_cliff2.py : careful first-moment cliff measurement (EX and event counts, G2 tracked)
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
src=open(r'D:/Users/15272/Desktop/AI4MATH/research/r1934_olap_hq.py',encoding='utf-8').read()
exec(src.split("if __name__=='__main__':")[0])
OUT=r'D:/Users/15272/Desktop/AI4MATH/logs/r1943_cliff2.json'

def job3(n,d,G,seed,swaps=500):
    rng=Rng(seed); t0=time.time(); Xs=[]; fails=0
    k=n*d//(2*d-2) if (n*d)%(2*d-2)==0 else (n*d)//(2*d-2)
    for gi in range(G):
        e=sample_dregular(n,d,rng,swaps)
        if e is None: fails+=1; continue
        Xr,pfm=scan_pf(n,d,e,k)
        Xs.append(len(pfm))
    G2=len(Xs); tot=sum(Xs); EX=tot/G2 if G2 else float('nan')
    # 95% upper bound on EX when tot==0: EX <= 3/G2
    rec=dict(n=n,d=d,k=k,Greq=G,G=G2,fails=fails,events=tot,EX=EX,secs=time.time()-t0,seed=seed)
    if tot>0:
        EX2=sum(x*x for x in Xs)/G2; rec['ratio']=EX2/(EX*EX)
        rec['EX2']=EX2
    print('n=%2d d=%d k=%2d Greq=%4d G=%4d fails=%3d events=%5d EX=%.5f%s  %4.0fs'%(
        n,d,k,G,G2,fails,tot,EX,('' if tot==0 else ' ratio=%.4f'%rec['ratio']),rec['secs']),flush=True)
    arr=[]
    try: arr=json.load(open(OUT,encoding='utf-8'))
    except Exception: arr=[]
    arr.append(rec); json.dump(arr,open(OUT,'w',encoding='utf-8'))
    return rec

pts=[(24,6,600,201024),(30,6,300,201030),(36,6,150,201036),
     (32,5,300,201032),(40,5,300,201040),(48,5,150,201048),
     (16,5,800,201016)]
for (n,d,G,seed) in pts:
    try: job3(n,d,G,seed)
    except Exception as ex: print('FAIL',n,d,repr(ex),flush=True)
print('ALL DONE')
