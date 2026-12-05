import json, math, sys, glob
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
def kap(rows):
    R=[r for r in rows if r["X_raw"]>1 and r["X_pf"]>=1]
    x=np.log(np.array([r["X_raw"] for r in R],float))
    z=np.log(np.array([r["X_pf"] for r in R],float))-x
    c=float(np.corrcoef(x,z)[0,1])
    # bootstrap
    rng=np.random.default_rng(3); bs=[]
    for _ in range(300):
        ii=rng.integers(0,len(R),len(R)); cc=float(np.corrcoef(x[ii],z[ii])[0,1]); bs.append(1-abs(cc))
    return len(R), 1-abs(c), float(np.std(bs,ddof=1)), float(np.mean(x)), float(np.var(x,ddof=1)), float(np.var(z,ddof=1))
for p in sorted(glob.glob("logs/r1626g_n48*.json"))+sorted(glob.glob("logs/r1627b_d4_n48s*.json")):
    d=json.load(open(p)); runs=d if isinstance(d,list) else [d]
    rows=[]
    for run in runs:
        if isinstance(run,dict) and run.get("rows"): rows.extend(run["rows"])
    if not rows: continue
    G,k,se,mx,vx,vz=kap(rows)
    print("%-40s G=%4d kappa=%.4f +-%.4f  meanlogX=%.3f varx=%.4f varz=%.4f"%(p.split("/")[-1],G,k,se,mx,vx,vz))
