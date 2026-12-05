import json, math, sys, glob, os
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
def kap(xs_, zs_):
    x=np.log(np.array(xs_,float)); z=np.log(np.array(zs_,float))-x
    cc=float(np.corrcoef(x,z)[0,1])
    rng=np.random.default_rng(19); bs=[]
    for _ in range(300):
        ii=rng.integers(0,len(x),len(x)); bs.append(1-abs(float(np.corrcoef(x[ii],z[ii])[0,1])))
    return len(x), 1-abs(cc), float(np.std(bs,ddof=1))
# far files: pg N + cnt[2]=anom
for n in (45,48,51,54):
    X=[];P=[]
    files=[p for p in sorted(glob.glob("logs/r1624a_far*.json")) if ("far%d"%n) in os.path.basename(p) or ("far%db"%n) in os.path.basename(p) or ("far%dc"%n) in os.path.basename(p) or ("far%dd"%n) in os.path.basename(p)]
    per=[]
    for p in files:
        try: d=json.load(open(p))
        except Exception: continue
        runs=d if isinstance(d,list) else [d]
        for run in runs:
            pg=run.get("pg")
            if not pg: continue
            Ns=pg["N"]; cnt=pg["cnt"]
            xs=[N for N in Ns if N>1]; zs=[N-c[2] for N,c in zip(Ns,cnt) if N>1 and (N-c[2])>=1]
            if len(xs)<5: continue
            # need pairs: recompute both lists aligned
            xa=[];za=[]
            for N,c in zip(Ns,cnt):
                pf=N-c[2]
                if N>1 and pf>=1: xa.append(N); za.append(pf)
            X.extend(xa); P.extend(za)
            per.append((os.path.basename(p),len(xa),kap(xa,za)[1]))
    if X:
        G,k,se=kap(X,P)
        print("\nn=%d far pooled: G=%d kappa=%.4f +- %.4f"%(n,G,k,se))
        for t in per: print("    %-28s G=%3d kappa=%.4f"%(t[0],t[1],t[2]))
