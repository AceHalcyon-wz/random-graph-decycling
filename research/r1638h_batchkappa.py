import json, math, sys, glob, os
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
def kappa(rows):
    R=[r for r in rows if r.get("X_raw",0)>1 and r.get("X_pf",0)>=1]
    if len(R)<8: return None
    x=np.log(np.array([r["X_raw"] for r in R],float)); z=np.log(np.array([r["X_pf"] for r in R],float))-x
    cc=float(np.corrcoef(x,z)[0,1])
    return len(R), 1-abs(cc), x.mean(), x.var(ddof=1), z.var(ddof=1)
batches={}
for p in sorted(glob.glob("logs/*.json")):
    try: d=json.load(open(p))
    except Exception: continue
    runs=d if isinstance(d,list) else [d]
    for run in runs:
        if not (isinstance(run,dict) and run.get("rows")): continue
        if run.get("d",4)!=4: continue
        n=run.get("n")
        if n not in (36,39,42,45,48,51): continue
        if "rows" in run and all(k in run["rows"][0] for k in ("X_raw","X_pf")):
            k=kappa(run["rows"])
            if k: batches.setdefault(n,[]).append((os.path.basename(p),k[0],k[1],k[3],k[4]))
allk={}
for n in sorted(batches):
    B=batches[n]; B.sort(key=lambda t:t[1])
    print("\n=== n=%d  batches=%d"%(n,len(B)))
    ws=0.0; wsum=0.0
    for name,G,k,vx,vz in B:
        print("   %-34s G=%4d kappa=%.4f varx=%.4f varz=%.4f winv_%.4f"%(name,G,k,vx,vz,1.0/(vx*vz)))
        w=G; ws+=w*k; wsum+=w
    ks=np.array([t[2] for t in B]); gs=np.array([t[1] for t in B],float)
    wmean=float((ks*gs).sum()/gs.sum())
    # between-batch sd (weighted)
    var=float((gs*(ks-wmean)**2).sum()/gs.sum())
    print("   weighted mean kappa=%.4f ; between-batch sd=%.4f (sem=%.4f) ; range %.4f-%.4f"%(wmean,math.sqrt(var),math.sqrt(var/len(B)),ks.min(),ks.max()))
    # pooled estimate: merge all rows? approximate by G-weighted mean and its sem using batch sd
    allk[n]=dict(n=n,nb=len(B),mean=wmean,sd=math.sqrt(var),sem=math.sqrt(var/len(B)),G=int(gs.sum()),
                 ks=ks.tolist(), gs=[int(g) for g in gs])
    # variance ratio: between-batch sd^2 vs typical bootstrap var
    bs=[1.0/(t[1]) for t in B]  # rough
    print("   implied per-batch relative shift rms: %.4f"%math.sqrt(var))
json.dump(allk, open("logs/r1638h_batchkappa.json","w"))
