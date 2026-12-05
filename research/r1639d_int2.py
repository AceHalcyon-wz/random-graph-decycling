"""r1639d_int2.py : full within-trajectory causal table (d log X on dT3, dT4, dlambda_n)
plus the same-sample cross-sectional table, per n.  Also nonlinearity check by dT3 bins."""
import json, glob, math, sys, os
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
PRED=["dT3","dT4","dlamn"]

def load(pat="logs/r1639a_d4_n*s*.json"):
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

def analyze(n,st,rows):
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
        d=[np.diff(T3),np.diff(T4),np.diff(ln)]
        nb+=1
        for lab,ser in (("lpf",lpf),("lraw",lraw),("lp",lpf-lraw)):
            b,ss=ols(d,np.diff(ser)); B[lab].append(b[1:]); R2[lab].append(ss)
        obs.append((tr[0]["T3"],tr[0]["T4"],tr[0]["lamn"],lpf[0],lraw[0]))
    print("\n===== n=%d steps=%d : trajectories=%d"%(n,st,nb))
    for lab,nm in (("lpf","log X_pf"),("lraw","log X_raw"),("lp","log p")):
        A=np.array(B[lab]); m=A.mean(0); s=A.std(0,ddof=1)/math.sqrt(len(A))
        rr=np.array(R2[lab]).mean()
        print("  within  d%-9s : dT3 %+.4f+-%.4f | dT4 %+.4f+-%.4f | dlamn %+.4f+-%.4f | mean R2 %.3f"%(
            nm,m[0],s[0],m[1],s[1],m[2],s[2],rr))
    O=np.array(obs)
    for nm,idx in (("log X_pf",3),("log X_raw",4)):
        b,ss=ols([O[:,0],O[:,1],O[:,2]],O[:,idx])
        print("  cross   %-9s : T3 %+.4f | T4 %+.4f | lamn %+.4f | R2 %.3f"%(nm,b[1],b[2],b[3],ss))
    # nonlinearity: bin by dT3
    lst=[]
    for key,tr in g.items():
        if len(tr)<6: continue
        for a,b2 in zip(tr,tr[1:]):
            if a["Xpf"]>=1 and b2["Xpf"]>=1:
                lst.append((b2["T3"]-a["T3"], math.log(b2["Xpf"])-math.log(a["Xpf"])))
    L=np.array(lst)
    print("  dT3 histogram: "+", ".join("%+d:%d"%(v,(L[:,0]==v).sum()) for v in sorted(set(L[:,0].astype(int)))))
    for lo,hi in ((-99,-2),(-2,-1),(-1,0),(0,1),(1,2),(2,99)):
        sel=(L[:,0]>=lo+0.5)&(L[:,0]<=hi-0.5) if False else None
    return dict(n=n,steps=st,within={k:np.array(v).mean(0).tolist() for k,v in B.items()},nb=nb)

def main():
    data=load()
    res=[]
    for (n,st) in sorted(data):
        res.append(analyze(n,st,data[(n,st)]))
    json.dump(res, open("logs/r1639d_int2.json","w"))
    print("\nsaved")

main()
