import json,glob,os,sys,collections
sys.stdout.reconfigure(encoding="utf-8")
c=collections.Counter()
for p in sorted(glob.glob("logs/r1639a_d4_*s*.json")):
    d=json.load(open(p)); c[(d["n"],d.get("steps"),d.get("G"))]+=1
for k,v in sorted(c.items()): print(k,v)
print("---- single-predictor cross-sections")
import numpy as np
seen=set()
for p in sorted(glob.glob("logs/r1639a_d4_*s*.json")):
    d=json.load(open(p)); key=(d["n"],d.get("steps"))
    if key in seen: continue
    seen.add(key)
    rows=[r for r in d["rows"] if r["st"]==0 and r["Xpf"]>=1]
    T3=np.array([r["T3"] for r in rows],float); lpf=np.log([r["Xpf"] for r in rows]); lraw=np.log([r["Xr"] for r in rows])
    def sl(x,y): return float(np.cov(x,y,ddof=1)[0,1]/np.var(x,ddof=1))
    print("n=%d steps=%d graphs_in_this_file=%d  pf %+0.4f raw %+0.4f p %+0.4f"%(d["n"],d.get("steps"),len(rows),sl(T3,lpf),sl(T3,lraw),sl(T3,lpf-lraw)))
