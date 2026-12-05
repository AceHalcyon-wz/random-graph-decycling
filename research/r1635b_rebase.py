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
    B=math.sqrt(max(1-R2r,0)*max(1-R2p,0))*rho
    return dict(kappa=float(k),R2r=float(R2r),R2p=float(R2p),rhoE=rho,B=float(B))
A_=load("logs/r1634a_d4_n*.json"); B_=load("logs/r1635a_d4_n*.json"); C_=load("logs/r1632b_d4_n*.json")
rng=np.random.default_rng(3)
def boot(nm,D,n,keys=BASE,nb=150):
    x,z,cov=prep(D[n]); out=[]
    for _ in range(nb):
        idx=rng.integers(0,len(x),len(x))
        out.append(dec(x[idx],z[idx],{k:v[idx] for k,v in cov.items()},keys)["rhoE"])
    return float(np.std(out,ddof=1))
print("block  n   G   kappa    rhoE(T+6l)  se_boot   |B|     rhoE(T)  se_T")
recs={}
for nm,D in (("A",A_),("B",B_),("C",C_)):
    for n in sorted(D):
        G,T,L=len(T["G"] if False else prep(D[n])[0]),dec(*prep(D[n]),BASE),dec(*prep(D[n]),TSET)
        G=len(prep(D[n])[0])
        sb=boot(nm,D,n,BASE,120); st=boot(nm,D,n,TSET,120)
        recs[(nm,n)]=dict(G=G,kappa=T["kappa"],rhoE=T["rhoE"],se=sb,B=abs(T["B"]),rhoT=L["rhoE"],seT=st,BT=abs(L["B"]),R2r=T["R2r"],R2p=T["R2p"])
        print("%s  %2d %5d  %.4f  %+.3f+-%.3f  %.4f  %+.3f+-%.3f"%(nm,n,G,T["kappa"],T["rhoE"],sb,abs(T["B"]),L["rhoE"],st))
print("\npooled blocks A+B+C at n=39/42/45 (inverse-variance):")
for n in (39,42,45):
    vals=[(recs[k]["rhoE"],recs[k]["se"],k[0]) for k in recs if k[1]==n]
    w=[1/s**2 for _,s,_ in vals]; m=sum(x*wt for (x,_,_),wt in zip(vals,w))/sum(w); se=1/math.sqrt(sum(w))
    print("  n=%d blocks %s -> pooled %+.3f +- %.3f (chi2 %.1f/%d)"%(n,
        ", ".join("%s:%+.3f+-%.3f"%(t,r,s) for r,s,t in vals), m, se,
        sum(((r-m)/s)**2 for r,s,_ in vals), len(vals)-1))
print("\nsubsampling n=42 block A (G=%d)"%recs[("A",42)]["G"])
x,z,cov=prep(A_[42]); rng2=np.random.default_rng(9)
for m in (64,96,200,400,len(x)):
    vals=[]
    reps=60 if m<400 else (30 if m<len(x) else 1)
    for _ in range(reps):
        idx=rng2.choice(len(x),m,replace=False)
        vals.append(dec(x[idx],z[idx],{k:v[idx] for k,v in cov.items()},BASE)["rhoE"])
    print("  m=%4d reps=%2d mean=%+.3f sd=%.3f"%(m,reps,float(np.mean(vals)),float(np.std(vals,ddof=1)) if reps>1 else 0.0))
print("\nsubsampling n=39 blocks")
for nm in ("A","B"):
    D=A_ if nm=="A" else B_
    x,z,cov=prep(D[39]); rng3=np.random.default_rng(11)
    for m in (64,150,len(x)):
        vals=[]; reps=40 if m<len(x) else 1
        for _ in range(reps):
            idx=rng3.choice(len(x),m,replace=False)
            vals.append(dec(x[idx],z[idx],{k:v[idx] for k,v in cov.items()},BASE)["rhoE"])
        print("  %s n=39 m=%4d reps=%2d mean=%+.3f sd=%.3f"%(nm,m,reps,float(np.mean(vals)),float(np.std(vals,ddof=1)) if reps>1 else 0.0))
json.dump({"recs":{"%s_%d"%k:v for k,v in recs.items()}},open("logs/r1635b_rebase.json","w"))
print("\nsaved")
