import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E=json.load(open("logs/r1634b_ext.json"))
D=json.load(open("logs/r1638a_PQsets.json"))
ns=D["ns"]; SETS=["T","T+l","T+6","T+6l","ALL"]
print("n   " + "  ".join("%-17s"%s for s in SETS))
for key in ("Q","P"):
    print("--",key)
    for n in ns:
        row=[E[st][str(n)] for st in SETS]
        vals=[]
        for st,d in zip(SETS,row):
            g=math.sqrt(d["R2r"]*d["R2p"]); P=1-g; Q=g*(1-abs(d["corrL"]))
            vals.append(Q if key=="Q" else P)
        print("%2d  "%n + "  ".join("%.4f (g%.3f cL%.3f)"%(vals[i],math.sqrt(row[i]["R2r"]*row[i]["R2p"]),abs(row[i]["corrL"])) for i in range(5)))
print()
print("ALL set: n, |corrL|, theta_deg, g, Q, P, kappa")
for r in D["rows"]:
    d=E["ALL"][str(r["n"])]; g=math.sqrt(d["R2r"]*d["R2p"]); cL=abs(d["corrL"])
    print("%2d  %.4f  %6.2f  %.4f  %.4f  %.4f  %.4f"%(r["n"],cL,math.degrees(math.acos(cL)),g,r["Q"],r["P"],r["kappa"]))
def fit(xs,ys):
    x=np.array(xs,float); lx=np.log(x); ly=np.log(np.array(ys,float))
    A=np.column_stack([np.ones_like(lx),lx]); b,*_=np.linalg.lstsq(A,ly,rcond=None)
    res=ly-A@b; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A)
    return float(b[1]), float(math.sqrt(cov[1,1]))
for lab,st in (("ALL",  "ALL"),):
    for k,fn in (("|corrL|",lambda d: abs(d["corrL"])), ("theta",lambda d: math.degrees(math.acos(abs(d["corrL"])))), ("g",lambda d: math.sqrt(d["R2r"]*d["R2p"]))):
        vals=[fn(E[st][str(n)]) for n in ns]
        print("%s %-9s ~ n^(%+.3f +- %.3f) vals %.4f..%.4f"%(lab,k,*fit(ns,vals),vals[0],vals[-1]))
# combined kappa exponent
ks=[("A(r1634a)",-1.222,0.130),("hi(r1631f)",-1.533,0.076),("far(r1628)",-1.400,0.052)]
w=[1/s**2 for _,_,s in ks]; mu=sum(wi*v for wi,(_,v,_) in zip(w,ks))/sum(w); se=1/math.sqrt(sum(w))
chi=sum(wi*(v-mu)**2 for wi,(_,v,_) in zip(w,ks))
print("\nkappa exponent combined: %+.3f +- %.3f  chi2=%.2f/2  scaledsd=%.1f%%"%(mu,se,chi,100*(math.sqrt(chi/2)-1)))
for lab,v,s in ks: print("   %-12s %+.3f +- %.3f"%(lab,v,s))
json.dump(dict(mu=mu,se=se,chi=chi,ks=ks), open("logs/r1638b_combined.json","w"))
print("saved")
