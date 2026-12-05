"""r1641b_int2_d3.py : within-trajectory causal table for an arbitrary probe glob.
usage: r1641b_int2_d3.py <glob> [outjson]
Same estimator as r1639d_int2.py (per-trajectory OLS on differences, then
average over trajectories); prints within-trajectory and same-sample
cross-sectional coefficients for log X_pf, log X_raw, log p."""
import json, glob, math, sys, os
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def load(pat):
    out={}
    for p in sorted(glob.glob(pat)):
        try: d=json.load(open(p))
        except Exception: continue
        n=d["n"]; st=d.get("steps",0); tag=os.path.basename(p)[:-5]
        for r in d["rows"]:
            r["tag"]=tag; r["STEPS"]=st
        out.setdefault((n,st),[]).extend(d["rows"])
    return out

def ols(X,y):
    X=np.column_stack([np.ones(len(y))]+[np.asarray(c,float) for c in X])
    y=np.asarray(y,float)
    b,*_=np.linalg.lstsq(X,y,rcond=None)
    resid=y-X@b
    ss=float(1-resid.var()/y.var()) if y.var()>0 else 0.0
    return b,ss

def trajs(rows):
    g={}
    for r in rows: g.setdefault((r["tag"],r["gi"]),[]).append(r)
    for k in g: g[k].sort(key=lambda r:r["st"])
    return g

def analyze(n,st,rows,out):
    g=trajs(rows)
    B={k:[] for k in ("lpf","lraw","lp")}
    R2={k:[] for k in ("lpf","lraw","lp")}
    obs=[]; nb=0
    for key,tr in g.items():
        tr=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
        if len(tr)<6: continue
        lpf=np.log([r["Xpf"] for r in tr]); lraw=np.log([r["Xr"] for r in tr])
        T3=np.array([r["T3"] for r in tr],float); T4=np.array([r["T4"] for r in tr],float)
        ln=np.array([r["lamn"] for r in tr],float)
        dd=[np.diff(T3),np.diff(T4),np.diff(ln)]
        nb+=1
        for lab,ser in (("lpf",lpf),("lraw",lraw),("lp",lpf-lraw)):
            b,ss=ols(dd,np.diff(ser)); B[lab].append(b[1:]); R2[lab].append(ss)
        obs.append((tr[0]["T3"],tr[0]["T4"],tr[0]["lamn"],lpf[0],lraw[0],nr(tr)))
    print("\n===== n=%d steps=%d : trajectories=%d"%(n,st,nb))
    rec=dict(n=n,steps=st,nb=nb,within={},R2={},cross={})
    for lab,nm in (("lpf","log X_pf"),("lraw","log X_raw"),("lp","log p")):
        A=np.array(B[lab]); m=A.mean(0); s=A.std(0,ddof=1)/math.sqrt(max(1,len(A)))
        rr=float(np.array(R2[lab]).mean())
        print("  within  d%-9s : dT3 %+.4f+-%.4f | dT4 %+.4f+-%.4f | dlamn %+.4f+-%.4f | mean R2 %.3f"%(
            nm,m[0],s[0],m[1],s[1],m[2],s[2],rr))
        rec["within"][lab]=[float(x) for x in m]; rec["R2"][lab]=rr
        rec["within"][lab+"_se"]=[float(x) for x in s]
    O=np.array(obs)
    for nm,idx,key in (("log X_pf",3,"lpf"),("log X_raw",4,"lraw")):
        b,ss=ols([O[:,0],O[:,1],O[:,2]],O[:,idx])
        print("  cross   %-9s : T3 %+.4f | T4 %+.4f | lamn %+.4f | R2 %.3f"%(nm,b[1],b[2],b[3],ss))
        rec["cross"][key]=[float(x) for x in b[1:]]+[float(ss)]
    return rec

def nr(tr):
    return float(np.mean([r["Xpf"]/r["Xr"] for r in tr]))

def main():
    pat=sys.argv[1] if len(sys.argv)>1 else "logs/r1641a_d3_n*s*.json"
    outp=sys.argv[2] if len(sys.argv)>2 else "logs/r1641b_int2_d3.json"
    data=load(pat)
    res=[]
    for (n,st) in sorted(data):
        res.append(analyze(n,st,data[(n,st)],outp))
    json.dump(res, open(outp,"w"))
    print("\nsaved", outp)

main()
