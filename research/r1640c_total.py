import json,glob,os,math,sys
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
def slope(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    return float(np.cov(x,y,ddof=1)[0,1]/np.var(x,ddof=1))
res={}
for key in sorted(load()):
    n,st=key; rows=load()[key]
    g={}
    for r in rows: g.setdefault((r["tag"],r["gi"]),[]).append(r)
    for k in g: g[k].sort(key=lambda r:r["st"])
    per={"lpf":[],"lraw":[],"lp":[]}
    PD=[]; PL=[]
    for k,tr in g.items():
        tr=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
        if len(tr)<6: continue
        T3=np.array([r["T3"] for r in tr],float)
        lpf=np.log([r["Xpf"] for r in tr]); lraw=np.log([r["Xr"] for r in tr])
        d=np.diff(T3)
        if np.var(d,ddof=1)==0: continue
        per["lpf"].append(slope(d,np.diff(lpf))); per["lraw"].append(slope(d,np.diff(lraw)))
        per["lp"].append(slope(d,np.diff(lpf)-np.diff(lraw)))
        PD.append(d); PL.append((np.diff(lpf),np.diff(lraw)))
    print("\n== n=%d steps=%d graphs=%d"%(n,st,len(per["lpf"])))
    out={}
    for lab in ("lpf","lraw","lp"):
        A=np.array(per[lab]); m=A.mean(); s=A.std(ddof=1)/math.sqrt(len(A))
        out[lab]=(m,s)
        print("   per-graph TOTAL effect of dT3 on %-4s : %+0.4f +- %.4f  (sd %.4f)"%(lab,m,s,A.std(ddof=1)))
    dT3=np.concatenate(PD); dpf=np.concatenate([p[0] for p in PL]); draw=np.concatenate([p[1] for p in PL])
    print("   pooled  TOTAL: pf %+0.4f | raw %+0.4f | p %+0.4f"%(slope(dT3,dpf),slope(dT3,draw),slope(dT3,dpf-draw)))
    res["%d_%d"%(n,st)]={k:list(v) for k,v in out.items()}
json.dump(res,open("logs/r1640c_totaleffect.json","w")); print("\nsaved")
