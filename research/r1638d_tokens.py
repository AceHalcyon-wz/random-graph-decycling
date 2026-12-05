import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E=json.load(open("logs/r1634b_ext.json"))
D=json.load(open("logs/r1638a_PQsets.json"))
SUB=json.load(open("logs/r1638c_subsample.json"))
COMB=json.load(open("logs/r1638b_combined.json"))
SETS=["T","T+l","T+6","T+6l","ALL"]
ns=D["ns"]
def fit(xs,ys):
    x=np.array(xs,float); lx=np.log(x); ly=np.log(np.array(ys,float))
    A=np.column_stack([np.ones_like(lx),lx]); b,*_=np.linalg.lstsq(A,ly,rcond=None)
    res=ly-A@b; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A)
    return float(b[1]), float(math.sqrt(cov[1,1]))
def PQ(d):
    g=math.sqrt(d["R2r"]*d["R2p"]); return 1-g, g*(1-abs(d["corrL"]))
tok={}
# per-set P,Q series and exponents
for st in SETS:
    P=[PQ(E[st][str(n)])[0] for n in ns]; Q=[PQ(E[st][str(n)])[1] for n in ns]
    tok["P51_"+st]=P[-1]; tok["Q51_"+st]=Q[-1]; tok["P21_"+st]=P[0]; tok["Q21_"+st]=Q[0]
    tok["PEXP_"+st]=fit(ns,P); tok["QEXP_"+st]=fit(ns,Q)
    tok["KMINEXP_"+st]=fit(ns,[E[st][str(n)]["kmin"] for n in ns])
tok["KAPPA"]=[E["T"][str(n)]["kappa"] for n in ns]
tok["KAPEXP_A"]=fit(ns,tok["KAPPA"])
tok["KMINMAX"]=[max(E[st][str(n)]["kmin"] for st in SETS) for n in ns]
tok["KAPMINEXP_MAX"]=fit(ns,tok["KMINMAX"])
tok["GAPEXP"]=fit(ns,[r["kappa"]-max(r["kmin"].values()) for r in D["rows"]])
tok["RATIO"]=[r["kappa"]/max(r["kmin"].values()) for r in D["rows"]]
d=E["ALL"]
tok["THETA"]=[math.degrees(math.acos(abs(d[str(n)]["corrL"]))) for n in ns]
tok["CL"]=[abs(d[str(n)]["corrL"]) for n in ns]
tok["G"]=[math.sqrt(d[str(n)]["R2r"]*d[str(n)]["R2p"]) for n in ns]
tok["THEXP"]=fit(ns,tok["THETA"]); tok["CLXEXP"]=fit(ns,tok["CL"]); tok["GEXP"]=fit(ns,tok["G"])
tok["COMB"]=COMB
# subsample calibration
cal={}
for n in ("36","39","42","45","51"):
    if n not in SUB: continue
    S=SUB[n]; G=S["G"]; full=S["full"]["ALL"]
    rows=[]
    for m,rec in sorted(S["subs"].items(), key=lambda x:int(x[0])):
        rows.append(dict(m=int(m), Q=rec["Q"]["mean"], Qsd=rec["Q"]["sd"], P=rec["P"]["mean"], Psd=rec["P"]["sd"],
                         cl=rec["cl"]["mean"], k=rec["kappa"]["mean"], ksd=rec["kappa"]["sd"], B=abs(rec["B"]["mean"]),
                         g=rec["g"]["mean"], R2r=rec["R2r"]["mean"], R2p=rec["R2p"]["mean"]))
    cal[n]=dict(G=G, full=dict(Q=full["Q"], P=full["P"], cl=abs(full["corrL"]), k=full["kappa"], B=abs(full["B"]),
                               g=full["g"], R2r=full["R2r"], R2p=full["R2p"]), subs=rows)
tok["CAL"]=cal
# subsample sd of Q at the G actually used
def qsd_at(n, Gtarget):
    if n not in SUB: return None
    S=SUB[n]; best=None
    for m,rec in sorted(S["subs"].items(), key=lambda x:int(x[0])):
        if best is None or abs(int(m)-Gtarget)<abs(int(best[0])-Gtarget): best=(int(m),rec)
    return best[0], best[1]["Q"]["sd"], best[1]["Q"]["mean"], S["full"]["ALL"]["Q"]
tok["BIAS42"]=qsd_at("42",96); tok["BIAS45"]=qsd_at("45",64)
json.dump(tok, open("logs/r1638_tok.json","w"), default=float)
print("KAPPA", ["%.4f"%v for v in tok["KAPPA"]])
print("KAPEXPA", tok["KAPEXP_A"])
for st in SETS:
    print("%-5s Pexp %+.2f+-%.2f  Qexp %+.2f+-%.2f  kminExp %+.2f+-%.2f   P51=%.4f Q51=%.4f"%(
        st,tok["PEXP_"+st][0],tok["PEXP_"+st][1],tok["QEXP_"+st][0],tok["QEXP_"+st][1],
        tok["KMINEXP_"+st][0],tok["KMINEXP_"+st][1],tok["P51_"+st],tok["Q51_"+st]))
print("KMINMAX exp",tok["KAPMINEXP_MAX"],"GAPexp",tok["GAPEXP"])
print("RATIO","/".join("%.2f"%v for v in tok["RATIO"]))
print("THETA %.2f -> %.2f exp %+.3f+-%.3f ; |corrL| %.4f->%.4f exp %+.3f+-%.3f ; g exp %+.3f+-%.3f"%(
    tok["THETA"][0],tok["THETA"][-1],tok["THEXP"][0],tok["THEXP"][1],tok["CL"][0],tok["CL"][-1],tok["CLXEXP"][0],tok["CLXEXP"][1],tok["GEXP"][0],tok["GEXP"][1]))
print("COMB", tok["COMB"]["mu"], tok["COMB"]["se"], tok["COMB"]["chi"])
for n in cal:
    print("n=%s G=%d full Q=%.4f P=%.4f k=%.4f | m=24 Q=%.4f P=%.4f | m=48 Q=%.4f | m=96 Q=%.4f | m=200 Q=%.4f"%(
        n,cal[n]["G"],cal[n]["full"]["Q"],cal[n]["full"]["P"],cal[n]["full"]["k"],
        [r for r in cal[n]["subs"] if r["m"]==24][0]["Q"] if any(r["m"]==24 for r in cal[n]["subs"]) else float("nan"),
        [r for r in cal[n]["subs"] if r["m"]==32][0]["Q"] if any(r["m"]==32 for r in cal[n]["subs"]) else float("nan"),
        [r for r in cal[n]["subs"] if r["m"]==48][0]["Q"] if any(r["m"]==48 for r in cal[n]["subs"]) else float("nan"),
        [r for r in cal[n]["subs"] if r["m"]==96][0]["Q"] if any(r["m"]==96 for r in cal[n]["subs"]) else float("nan"),
        [r for r in cal[n]["subs"] if r["m"]==200][0]["Q"] if any(r["m"]==200 for r in cal[n]["subs"]) else float("nan")))
print("BIAS42",tok["BIAS42"],"BIAS45",tok["BIAS45"])