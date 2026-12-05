import json, glob, math, sys, os
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def load(pat="logs/r1639a_d4_n*s*.json"):
    out={}
    for p in sorted(glob.glob(pat)):
        try: d=json.load(open(p))
        except Exception: continue
        st=d.get("steps",0); tag=os.path.basename(p)[:-5]
        for r in d["rows"]: r["tag"]=tag
        out.setdefault((d["n"],st),[]).extend(d["rows"])
    return out

def trajs(rows):
    g={}
    for r in rows: g.setdefault((r["tag"],r["gi"]),[]).append(r)
    for k in g: g[k].sort(key=lambda r:r["st"])
    return g

def fit(cols,y):
    M=np.column_stack([np.ones(len(y))]+[np.asarray(c,float) for c in cols]); y=np.asarray(y,float)
    b,*_=np.linalg.lstsq(M,y,rcond=None); res=y-M@b
    return b, float(1-res.var()/y.var())

data=load(); OUT={}
for key in sorted(data):
    n,st=key; g=trajs(data[key])
    rows=[]
    var={k:[] for k in ("T3","T4","ln","lpf","lraw")}
    for k2,tr in g.items():
        tr=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
        if len(tr)<6: continue
        T3=np.array([r["T3"] for r in tr],float); T4=np.array([r["T4"] for r in tr],float)
        ln=np.array([r["lamn"] for r in tr],float)
        lpf=np.log([r["Xpf"] for r in tr]); lraw=np.log([r["Xr"] for r in tr])
        for nm,v in (("T3",T3),("T4",T4),("ln",ln),("lpf",lpf),("lraw",lraw)):
            var[nm].append(float(np.var(v,ddof=1)))
        rows.append((np.diff(T3),np.diff(T4),np.diff(ln),np.diff(lpf),np.diff(lraw)))
    dT3=np.concatenate([r[0] for r in rows]); dT4=np.concatenate([r[1] for r in rows])
    dln=np.concatenate([r[2] for r in rows]); dpf=np.concatenate([r[3] for r in rows]); draw=np.concatenate([r[4] for r in rows])
    dpp=dpf-draw
    vT3=np.mean(var["T3"]); vT4=np.mean(var["T4"]); vln=np.mean(var["ln"])
    vpf=np.mean(var["lpf"]); vraw=np.mean(var["lraw"])
    print("\n== n=%d steps=%d diffs=%d graphs=%d"%(n,st,len(dT3),len(rows)))
    b,ss=fit([dT3],dpf); print("   linear dpf on dT3: %+0.4f  R2=%.4f"%(b[1],ss))
    for lo,hi in ((-2,-1),(-1,0),(0,1),(1,2)):
        s=(dT3>=lo)&(dT3<=hi)
        if s.sum()>100:
            bb,_=fit([dT3[s]],dpf[s])
            braw,_=fit([dT3[s]],draw[s])
            print("      window [%+d,%+d] n=%5d : pf slope %+0.4f | raw slope %+0.4f"%(lo,hi,s.sum(),bb[1],braw[1]))
    a3pf,r2pf=fit([dT3,dT4,dln],dpf); a3raw,r2raw=fit([dT3,dT4,dln],draw); a3p,r2p=fit([dT3,dT4,dln],dpp)
    print("   causal a3 = pf %+0.4f (R2 %.3f) | raw %+0.4f (R2 %.3f) | p %+0.4f (R2 %.3f)"%(a3pf[1],r2pf,a3raw[1],r2raw,a3p[1],r2p))
    print("   identity a3pf=a3raw+a3p : %+0.4f vs %+0.4f"%(a3pf[1],a3raw[1]+a3p[1]))
    print("   within Var: T3 %.3f T4 %.3f ln %.4f | Var(logpf) %.5f Var(lograw) %.5f"%(vT3,vT4,vln,vpf,vraw))
    print("   causal exc_T3 = a3^2 Var(T3) = %.5f  (observational R1627 form 0.0845^2*4.15=%.5f)"%(a3pf[1]**2*vT3,0.0845**2*4.15))
    OUT["%d_%d"%(n,st)]=dict(a3pf=a3pf[1].item(),a3raw=a3raw[1].item(),a3p=a3p[1].item(),vT3=vT3,vpf=vpf,vraw=vraw,r2pf=r2pf,r2raw=r2raw,r2p=r2p)
json.dump(OUT,open("logs/r1640a_extras.json","w")); print("\nsaved")
