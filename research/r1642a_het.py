"""r1642a_het.py : heterogeneity / effect-modification analysis of the causal T3
response measured along swap trajectories.

For every trajectory we fit  dlog X = b0 + b3 dT3 + b4 dT4 + bl dlamn  and keep
b3 together with its OLS standard error and the trajectory's baseline graph
statistics.  Then we ask (a) whether b3 is over-dispersed relative to its OLS
noise (i.e. real graph-to-graph heterogeneity) and (b) whether b3 depends on the
baseline structure (effect modification).

usage: r1642a_het.py <glob> [outjson]
"""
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

def trajs(rows):
    g={}
    for r in rows: g.setdefault((r["tag"],r["gi"]),[]).append(r)
    for k in g: g[k].sort(key=lambda r:r["st"])
    return g

def fit_one(tr, layer):
    if layer=="lpf": y=np.log([r["Xpf"] for r in tr])
    elif layer=="lraw": y=np.log([r["Xr"] for r in tr])
    else: y=np.log([r["Xpf"] for r in tr])-np.log([r["Xr"] for r in tr])
    T3=np.array([r["T3"] for r in tr],float); T4=np.array([r["T4"] for r in tr],float)
    ln=np.array([r["lamn"] for r in tr],float)
    yy0=np.diff(np.asarray(y,float))
    X=np.column_stack([np.ones(len(yy0)),np.diff(T3),np.diff(T4),np.diff(ln)])
    yy=yy0
    b,res,*_=np.linalg.lstsq(X,yy,rcond=None)
    resid=yy-X@b
    dof=max(1,len(yy)-4)
    s2=float(resid@resid/dof)
    XtXi=np.linalg.pinv(X.T@X)
    se3=math.sqrt(max(s2*float(XtXi[1,1]),1e-14))
    return float(b[1]), se3, float(np.var(yy)-np.var(resid))/max(np.var(yy),1e-12)

def analyze(n,st,rows):
    g=trajs(rows)
    recs=[]
    for key,tr in g.items():
        tr=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
        if len(tr)<8: continue
        b3,se3,r2=fit_one(tr,"lpf")
        b3r,se3r,r2r=fit_one(tr,"lraw")
        b3p,se3p,r2p=fit_one(tr,"lp")
        recs.append(dict(b3=b3,se3=se3,r2=r2,b3r=b3r,se3r=se3r,r2r=r2r,b3p=b3p,se3p=se3p,r2p=r2p,
                         T3_0=float(np.mean([r["T3"] for r in tr])),
                         T4_0=float(np.mean([r["T4"] for r in tr])),
                         lamn_0=float(np.mean([r["lamn"] for r in tr])),
                         lx_0=float(np.mean([math.log(r["Xpf"]) for r in tr])),
                         lr_0=float(np.mean([math.log(r["Xr"]) for r in tr]))))
    R={k:np.array([r[k] for r in recs],float) for k in recs[0]}
    m=len(recs); out={}
    print("\n===== n=%d steps=%d : graphs=%d"%(n,st,m))
    for lab,key,sek in (("log X_pf","b3","se3"),("log X_raw","b3r","se3r"),("log p","b3p","se3p")):
        b=R[key]; se=R[sek]
        mean=b.mean(); sd=b.std(ddof=1); sem=sd/math.sqrt(m); mse=float(se.mean())
        print("  %-9s b3 = %+.4f +- %.4f (sem across graphs) | mean OLS se %.4f | sd/se %.2f | R2 %.3f"%(
            lab,mean,sem,mse,sd/mse,float(R["r2" if key=="b3" else ("r2r" if key=="b3r" else "r2p")].mean())))
        out[lab]=dict(mean=mean,sem=sem,sd=sd,mean_se=mse,overdisp=sd/mse)
        # effect modification: weighted OLS of b3 on standardized baseline covariates
        C=np.column_stack([R["T3_0"],R["T4_0"],R["lamn_0"],R["lx_0"]])
        Cs=(C-C.mean(0))/C.std(0)
        Xw=np.column_stack([np.ones(m),Cs]); W=1.0/np.maximum(se,1e-6)**2
        XtWX=Xw.T@(Xw*W[:,None]); XtWy=Xw.T@(W*b)
        coef=np.linalg.pinv(XtWX)@XtWy
        resid=b-Xw@coef
        cov=np.linalg.pinv(XtWX)*(float((W*resid**2).sum())/(m-5))
        secoef=np.sqrt(np.maximum(np.diag(cov),0))
        print("     effect modification (per sd of baseline): T3_0 %+.4f+-%.4f  T4_0 %+.4f+-%.4f  lamn_0 %+.4f+-%.4f  logX_0 %+.4f+-%.4f"%(
            coef[1],secoef[1],coef[2],secoef[2],coef[3],secoef[3],coef[4],secoef[4]))
        out[lab]["mod"]=dict(coef=[float(x) for x in coef], se=[float(x) for x in secoef])
        # tail fraction
        z=(b-mean)/max(sd,1e-9)
        print("     |z|>2: %.3f  |z|>3: %.3f  min %+.4f max %+.4f  (iqr %.4f)"%(
            float((np.abs(z)>2).mean()),float((np.abs(z)>3).mean()),b.min(),b.max(),
            float(np.percentile(b,75)-np.percentile(b,25))))
    return dict(n=n,steps=st,G=m,out=out)

def main():
    pat=sys.argv[1] if len(sys.argv)>1 else "logs/r1639a_d4_n*s*.json"
    outp=sys.argv[2] if len(sys.argv)>2 else "logs/r1642a_het.json"
    data=load(pat)
    res=[analyze(n,st,data[(n,st)]) for (n,st) in sorted(data)]
    json.dump(res, open(outp,"w"))
    print("\nsaved",outp)

main()
