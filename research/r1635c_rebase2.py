import json, glob, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
def load(pattern):
    rows={}
    for p in sorted(glob.glob(pattern)):
        try: d=json.load(open(p))
        except Exception: continue
        for run in (d if isinstance(d,list) else [d]):
            if not (isinstance(run,dict) and run.get("rows")): continue
            rows.setdefault(int(run["n"]),[]).extend(run["rows"])
    return rows
def prep(rows):
    R=[r for r in rows if r["X_raw"]>1 and r["X_pf"]>=1]
    x=np.log(np.array([r["X_raw"] for r in R],float)); z=np.log(np.array([r["X_pf"] for r in R],float))-x
    cov={k:np.array([r[k] for r in R],float) for k in ("T3","T4","T5","T6","K4","BF","lam2","lamn")}
    return x,z,cov
BASE=("T3","T4","T5","T6","lamn"); TSET=("T3","T4","T5")
def design(cov,keys):
    cols=[np.ones(len(cov["T3"]))]
    for k in keys:
        v=cov[k]
        if k in ("T6","K4","BF"): v=np.log(np.maximum(v,1e-9))
        cols.append(v)
    return np.column_stack(cols)
def ols(A,y):
    c,*_=np.linalg.lstsq(A,y,rcond=None); return c,y-A@c
def corr(a,b): return float(np.corrcoef(a,b)[0,1])
def dec(x,z,cov,keys):
    A=design(cov,keys); _,er=ols(A,x); _,ep=ols(A,z)
    R2r=1-np.var(er,ddof=1)/np.var(x,ddof=1); R2p=1-np.var(ep,ddof=1)/np.var(z,ddof=1)
    rho=corr(er,ep); k=1-abs(corr(x,z))
    Aterm=math.sqrt(max(R2r,0)*max(R2p,0))*corr(A@ols(A,x)[0],A@ols(A,z)[0])
    B=math.sqrt(max(1-R2r,0)*max(1-R2p,0))*rho
    return dict(kappa=float(k),R2r=float(R2r),R2p=float(R2p),rhoE=rho,B=float(B),A=float(Aterm))
A_=load("logs/r1634a_d4_n*.json"); B_=load("logs/r1635a_d4_n*.json"); C_=load("logs/r1632b_d4_n*.json")
rng=np.random.default_rng(21)
def boot(D,n,keys,nb=200):
    x,z,cov=prep(D[n]); out=[]
    for _ in range(nb):
        idx=rng.integers(0,len(x),len(x))
        out.append(dec(x[idx],z[idx],{k:v[idx] for k,v in cov.items()},keys))
    res={}
    for key in ("kappa","rhoE","B","A","R2r","R2p"):
        arr=np.array([o[key] for o in out]); res[key]=float(np.std(arr,ddof=1))
    return res
print("block n   G     kappa(se)        rhoE(se)        B(se)            A(se)")
tbl={}
for nm,D in (("A",A_),("B",B_),("C",C_)):
    for n in sorted(D):
        x,z,cov=prep(D[n]); d=dec(x,z,cov,BASE); s=boot(D,n,BASE,200)
        tbl[(nm,n)]=dict(G=len(x),**d,se=s)
        print("%s %2d %5d  %.4f(%.4f)  %+.3f(%.3f)  %+.4f(%.4f)  %+.4f(%.4f)"%(nm,n,len(x),d["kappa"],s["kappa"],d["rhoE"],s["rhoE"],d["B"],s["B"],d["A"],s["A"]))
print("\npooled rhoE / B at n=39,42,45 (inverse-variance on rhoE):")
for n in (39,42,45):
    ks=[k for k in tbl if k[1]==n]
    w=[1/tbl[k]["se"]["rhoE"]**2 for k in ks]; m=sum(tbl[k]["rhoE"]*wi for k,wi in zip(ks,w))/sum(w); se=1/math.sqrt(sum(w))
    chi=sum(((tbl[k]["rhoE"]-m)/tbl[k]["se"]["rhoE"])**2 for k in ks)
    print("  n=%d rhoE %+.3f+-%.3f chi2=%.2f/%d"%(n,m,se,chi,len(ks)-1))
    bw=[1/max(tbl[k]["se"]["B"],1e-6)**2 for k in ks]
    print("        B: "+" ".join("%s=%+.4f+-%.4f"%(k[0],tbl[k]["B"],tbl[k]["se"]["B"]) for k in ks))
json.dump({"tbl":{"%s_%d"%k:{"G":v["G"],"kappa":v["kappa"],"rhoE":v["rhoE"],"B":v["B"],"A":v["A"],"R2r":v["R2r"],"R2p":v["R2p"],
  "se":v["se"]} for k,v in tbl.items()}},open("logs/r1635c_rebase2.json","w"))
print("\nsaved logs/r1635c_rebase2.json")
