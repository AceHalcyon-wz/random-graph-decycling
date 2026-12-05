import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E=json.load(open("logs/r1634b_ext.json"))
def PQ(d):
    g=math.sqrt(d["R2r"]*d["R2p"]); return 1-g, g*(1-abs(d["corrL"]))
D=E["T+6l"]; ns=sorted([int(k) for k in D if k.isdigit()])
S={k:[] for k in ("k","DA","P","Q","B","rB","ratio","g","cL","sig")}
for n in ns:
    d=D[str(n)]; P,Q=PQ(d); A=d["A"]; B=d["B"]; sig=1 if A*B>0 else -1
    S["k"].append(d["kappa"]); S["DA"].append(1-abs(A)); S["P"].append(P); S["Q"].append(Q)
    S["B"].append(abs(B)); S["rB"].append(abs(B)/(1-abs(A))); S["ratio"].append(P/Q)
    S["g"].append(math.sqrt(d["R2r"]*d["R2p"])); S["cL"].append(d["corrL"]); S["sig"].append(sig)
def fit(xs,ys,logx=True):
    x=np.array(xs,float); y=np.log(np.array(ys,float))
    A=np.column_stack([np.ones_like(x), np.log(x) if logx else x])
    b,*_=np.linalg.lstsq(A,y,rcond=None); res=y-A@b; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A)
    return (float(b[1]), float(math.sqrt(cov[1,1])))
fp={}
for lab,vals in (("P",S["P"]),("Q",S["Q"]),("DA",S["DA"]),("B",S["B"])):
    fp[lab]=dict(pow=fit(ns,vals,True), exp=fit(ns,vals,False))
late=[i for i,n in enumerate(ns) if n>=42]
fp["B42"]=dict(exp=fit([ns[i] for i in late],[S["B"][i] for i in late],False))
Qlate=float(np.mean([S["Q"][i] for i in late])); Blate=float(np.mean([S["B"][i] for i in late]))
worst=0.0
for st in ("T","T+l","T+6","T+6l","ALL"):
    DD=E[st]
    for n in sorted([k for k in DD if k.isdigit()],key=int):
        d=DD[n]; sig=1 if d["A"]*d["B"]>0 else -1
        worst=max(worst, abs(d["kappa"]-((1-abs(d["A"]))-sig*abs(d["B"]))))
print("worst identity residual %.2e"%worst)
for k,v in fp.items(): print(k, {kk:(round(vv[0],4),round(vv[1],4)) for kk,vv in v.items()})
print("Qlate=%.4f Blate=%.4f"%(Qlate,Blate))
json.dump(dict(worst=worst,S=S,ns=ns,fp=fp,Qlate=Qlate,Blate=Blate), open("logs/r1636j_tokens.json","w"))
print("saved logs/r1636j_tokens.json")
