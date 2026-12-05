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
def fit(cols,y):
    M=np.column_stack([np.ones(len(y))]+[np.asarray(c,float) for c in cols]); y=np.asarray(y,float)
    b,*_=np.linalg.lstsq(M,y,rcond=None); res=y-M@b
    return b, float(1-res.var()/y.var())
for key in sorted(load()):
    n,st=key; rows=load()[key]
    g0=[r for r in rows if r["st"]==0 and r["Xpf"]>=1]
    T3=np.array([r["T3"] for r in g0],float); T4=np.array([r["T4"] for r in g0],float)
    ln=np.array([r["lamn"] for r in g0],float)
    lpf=np.log([r["Xpf"] for r in g0]); lraw=np.log([r["Xr"] for r in g0])
    G=len(g0)
    print("\n== n=%d steps=%d  graphs=%d  (step-0 cross section)"%(n,st,G))
    print("   means: T3 %.3f T4 %.3f lamn %.4f | Var(T3) %.3f Var(T4) %.3f Var(lamn) %.4f"%(
        T3.mean(),T4.mean(),ln.mean(),T3.var(ddof=1),T4.var(ddof=1),ln.var(ddof=1)))
    for nm,y in (("logXpf",lpf),("logXraw",lraw),("logp",lpf-lraw)):
        b1,r1=fit([T3],y); b3,r3=fit([T3,T4,ln],y)
        print("   %-8s single T3 %+0.4f (R2 %.3f) | 3-pred T3 %+0.4f T4 %+0.4f lamn %+0.4f (R2 %.3f)"%(
            nm,b1[1],r1,b3[1],b3[2],b3[3],r3))
    print("   corr(T3,lamn)=%+0.3f  corr(T3,T4)=%+0.3f"%(np.corrcoef(T3,ln)[0,1],np.corrcoef(T3,T4)[0,1]))
    print("   exc_pf=%.5f"%((np.exp(lpf).var(ddof=1)/np.exp(lpf).mean()**2)))
