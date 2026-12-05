"""r1643b_totals.py : d=3 total (single-predictor) causal slopes and the
T3-channel share with the ensemble Var(T3) measured at step 0."""
import json, glob, math, os, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

files={}
for p in sorted(glob.glob("logs/r1641a_d3_n*s*.json")):
    d=json.load(open(p)); files.setdefault((d["n"],d["steps"]),[]).append((os.path.basename(p)[:-5],d["rows"]))

varT3={16:1.329,20:1.404,24:1.335,28:1.372}   # R1627 probe values
exc3={16:0.00654,20:0.00732,24:0.00917,28:0.01121}
print("d=3 TOTAL (single predictor dT3) causal slopes + ensemble Var(T3) at step 0")
res={}
for (n,st),rb in sorted(files.items()):
    B={k:[] for k in ("pf","raw","p")}; T0=[]
    for tag,rows in rb:
        g={}
        for r in rows: g.setdefault(r["gi"],[]).append(r)
        for gi,tr in g.items():
            tr=sorted(tr,key=lambda r:r["st"])
            T0.append(tr[0]["T3"])
            tr2=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
            if len(tr2)<8: continue
            lpf=np.log([r["Xpf"] for r in tr2]); lraw=np.log([r["Xr"] for r in tr2])
            dT3=np.diff([r["T3"] for r in tr2])
            M=np.column_stack([np.ones(len(tr2)-1),dT3])
            for k,y in (("pf",lpf),("raw",lraw),("p",lpf-lraw)):
                b,*_=np.linalg.lstsq(M,np.diff(y),rcond=None); B[k].append(b[1])
    tot={k:float(np.mean(B[k])) for k in B}
    se={k:float(np.std(B[k],ddof=1)/math.sqrt(len(B[k]))) for k in B}
    v0=float(np.var(T0,ddof=1))
    a=tot["pf"]; share=R3=a*a*varT3[n]/exc3[n]
    res[n]=dict(tot=tot,se=se,varT3_step0=v0,G=len(T0))
    print("  n=%2d G=%3d | tot pf %+.4f(%.4f) raw %+.4f(%.4f) p %+.4f(%.4f) | add %.1e | VarT3(step0) %.3f (probe %.3f) | share %.3f"%(
        n,len(T0),tot["pf"],se["pf"],tot["raw"],se["raw"],tot["p"],se["p"],tot["pf"]-(tot["raw"]+tot["p"]),v0,varT3[n],share))
json.dump(res, open("logs/r1643b_totals.json","w"))
print("\nsaved logs/r1643b_totals.json")
