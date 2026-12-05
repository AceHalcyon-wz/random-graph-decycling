"""r1639c_intanalyze.py : within-trajectory (fixed-effects) causal slopes vs
cross-sectional (observational) slopes of log X on T3, T4, lambda_n."""
import json, glob, math, sys, os
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def load():
    out={}
    for p in sorted(glob.glob("logs/r1639a_d4_n*s*.json")):
        try: d=json.load(open(p))
        except Exception: continue
        n=d["n"]; rows=d["rows"]
        tag=os.path.basename(p).replace(".json","")
        for r in rows: r["tag"]=tag
        out.setdefault(n,[]).extend(rows)
    return out

def graph_traj(rows):
    g={}
    for r in rows: g.setdefault((r.get("tag",""),r["gi"]),[]).append(r)
    for k in g: g[k].sort(key=lambda r:r["st"])
    return g

def ols(X,y):
    X=np.column_stack([np.ones(len(y))]+[np.asarray(c,float) for c in X])
    b,*_=np.linalg.lstsq(X,np.asarray(y,float),rcond=None)
    resid=y-X@b
    ss=1-resid.var()/y.var() if y.var()>0 else 0.0
    return b, ss

def analyze(n, rows, name):
    g=graph_traj(rows)
    coefs={k:[] for k in ("lpf","lraw","lp")}
    obs=[]
    nsteps=0
    for gi,tr in g.items():
        tr=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
        if len(tr)<5: continue
        lpf=np.log([r["Xpf"] for r in tr]); lraw=np.log([r["Xr"] for r in tr])
        T3=np.array([r["T3"] for r in tr],float); T4=np.array([r["T4"] for r in tr],float)
        ln=np.array([r["lamn"] for r in tr],float)
        dT3=np.diff(T3); dT4=np.diff(T4); dln=np.diff(ln)
        if len(dT3)<4: continue
        nsteps+=len(dT3)
        for key,ser in (("lpf",lpf),("lraw",lraw),("lp",lpf-lraw)):
            b,ss=ols([dT3,dT4,dln],np.diff(ser))
            coefs[key].append(b[1])
        # cross-section at step 0
        obs.append((tr[0]["T3"],tr[0]["T4"],tr[0]["lamn"],lpf[0],lraw[0]))
    print("\n=== n=%d (%s): graphs=%d steps=%d"%(n,name,len(coefs["lpf"]),nsteps))
    for key,lab in (("lpf","d log X_pf"),("lraw","d log X_raw"),("lp","d log p")):
        a=np.array(coefs[key])
        boot=[np.mean(np.random.default_rng(s).choice(a,len(a))) for s in range(300)]
        print("  within-graph  %-11s slope on dT3 = %+.4f +- %.4f (boot) [sd %.4f, n=%d]"%(
            lab,a.mean(),np.std(boot,ddof=1),a.std(ddof=1),len(a)))
    O=np.array(obs)
    for j,(nm,idx) in enumerate((("log X_pf",3),("log X_raw",4))):
        b,ss=ols([O[:,0],O[:,1],O[:,2]],O[:,idx])
        print("  cross-section %-10s slope on T3 = %+.4f, T4 = %+.4f, lamn = %+.4f (R2=%.3f)"%(
            nm,b[1],b[2],b[3],ss))
    return dict(n=n,coefs=coefs)

def main():
    data=load()
    res=[]
    for n in sorted(data):
        # the long-trajectory segment is merged (steps=200) -- split by file
        res.append(analyze(n, data[n], "all files"))
    json.dump({str(r["n"]):{k:list(v) for k,v in r["coefs"].items()} for r in res},
              open("logs/r1639c_int.json","w"))
    print("\nsaved logs/r1639c_int.json")

main()
