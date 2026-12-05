import json, math, sys, glob, os, re
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
def kap(rows):
    R=[r for r in rows if r.get("X_raw",0)>1 and r.get("X_pf",0)>=1]
    if len(R)<8: return None
    x=np.log(np.array([r["X_raw"] for r in R],float)); z=np.log(np.array([r["X_pf"] for r in R],float))-x
    cc=float(np.corrcoef(x,z)[0,1])
    rng=np.random.default_rng(17); bs=[]
    for _ in range(200):
        ii=rng.integers(0,len(R),len(R)); bs.append(1-abs(float(np.corrcoef(x[ii],z[ii])[0,1])))
    return len(R), 1-abs(cc), float(np.std(bs,ddof=1))
runs={}
for p in sorted(glob.glob("logs/*.json")):
    b=os.path.basename(p)
    m=re.match(r"(r\d+[a-z]*_?d4_n(\d+))s(\d+)\.json$", b)
    if not m: 
        m2=re.match(r"(r\d+[a-z]*_d4_n(\d+))\.json$", b)
        if not m2: continue
        key=m2.group(1)
    else:
        key=m.group(1)
    try: d=json.load(open(p))
    except Exception: continue
    rr=d if isinstance(d,list) else [d]
    for run in rr:
        if not (isinstance(run,dict) and run.get("rows")): continue
        if run.get("d",4)!=4: continue
        n=int(run.get("n"))
        if n not in (36,39,42,45,48,51): continue
        runs.setdefault((n,key),[]).extend(run["rows"])
out={}
for n in (36,39,42,45,48,51):
    items=[]
    for (nn,key),rows in runs.items():
        if nn!=n: continue
        k=kap(rows)
        if k: items.append(dict(run=key,G=k[0],kappa=k[1],se=k[2]))
    if not items: continue
    items.sort(key=lambda t:t["kappa"])
    print("\n=== n=%d  runs=%d"%(n,len(items)))
    for it in items: print("   %-24s G=%4d kappa=%.4f (boot se %.4f)"%(it["run"],it["G"],it["kappa"],it["se"]))
    ks=np.array([t["kappa"] for t in items]); gs=np.array([t["G"] for t in items],float)
    wmean=float((ks*gs).sum()/gs.sum()); var=float((gs*(ks-wmean)**2).sum()/gs.sum())
    print("   weighted mean %.4f ; between-run sd %.4f ; sem %.4f ; boot-se mean %.4f ; ratio sd/bootse %.2f"%(
        wmean,math.sqrt(var),math.sqrt(var/len(items)),float(np.mean([t["se"] for t in items])),math.sqrt(var)/float(np.mean([t["se"] for t in items]))))
    out[n]=dict(items=items,mean=wmean,sd=math.sqrt(var),nb=len(items),G=int(gs.sum()))
json.dump(out, open("logs/r1638h_runkappa.json","w"))
print("\nsaved")
