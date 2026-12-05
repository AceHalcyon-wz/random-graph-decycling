"""r1643a_summary.py : assemble the R1636 tables (d=3 intervention mirror + homogeneity)."""
import json, glob, math, os, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def load(pat):
    out={}
    for p in sorted(glob.glob(pat)):
        try: d=json.load(open(p))
        except Exception: continue
        tag=os.path.basename(p)[:-5]
        out.setdefault((d["n"], d.get("steps",0)), []).append((tag, d["rows"]))
    return out

def cross(bases):
    A=np.array(bases,float)
    X=np.column_stack([np.ones(len(A)),A[:,0],A[:,1],A[:,2]])
    out={}
    for nm,idx in (("pf",3),("raw",4)):
        b,*_=np.linalg.lstsq(X,A[:,idx],rcond=None)
        e=A[:,idx]-X@b
        out[nm]=[float(x) for x in b[1:]]+[float(1-e.var()/A[:,idx].var())]
    return out

def within(rows_by_tag):
    B={k:[] for k in ("pf","raw","p")}; R2={k:[] for k in ("pf","raw","p")}; T3b=[]; bases=[]
    for tag,rows in rows_by_tag:
        g={}
        for r in rows: g.setdefault(r["gi"],[]).append(r)
        for gi,tr in g.items():
            tr=sorted(tr,key=lambda r:r["st"])
            tr=[r for r in tr if r["Xpf"]>=1 and r["Xr"]>=1]
            if len(tr)<8: continue
            T3b.append(float(np.mean([r["T3"] for r in tr])))
            bases.append([tr[0]["T3"],tr[0]["T4"],tr[0]["lamn"],float(np.log(tr[0]["Xpf"])),float(np.log(tr[0]["Xr"]))])
            lpf=np.log([r["Xpf"] for r in tr]); lraw=np.log([r["Xr"] for r in tr])
            y={"pf":lpf,"raw":lraw,"p":lpf-lraw}
            D=np.column_stack([np.ones(len(tr)-1),np.diff([r["T3"] for r in tr]),
                               np.diff([r["T4"] for r in tr]),np.diff([r["lamn"] for r in tr])])
            for k in B:
                yy=np.diff(y[k]); b,*_=np.linalg.lstsq(D,yy,rcond=None)
                B[k].append(b[1:]); e=yy-D@b
                R2[k].append(1-e.var()/yy.var() if yy.var()>0 else 0.0)
    m={k:np.array(B[k]) for k in B}
    return dict(G=int(len(m["pf"])),
                pf=m["pf"].mean(0).tolist(), raw=m["raw"].mean(0).tolist(), p=m["p"].mean(0).tolist(),
                pf_se=(m["pf"].std(0,ddof=1)/math.sqrt(len(m["pf"]))).tolist(),
                raw_se=(m["raw"].std(0,ddof=1)/math.sqrt(len(m["raw"]))).tolist(),
                p_se=(m["p"].std(0,ddof=1)/math.sqrt(len(m["p"]))).tolist(),
                R2={k:float(np.mean(R2[k])) for k in R2},
                varT3=float(np.var(T3b,ddof=1)), T3mean=float(np.mean(T3b)),
                cross=cross(bases))

d3=load("logs/r1641a_d3_n*s*.json")
res3={}
print("d=3 within-trajectory causal slopes (per dT3, dT4, dlamn) + within R^2")
for (n,st),rb in sorted(d3.items()):
    r=within(rb); res3[n]=r
    print("  n=%2d G=%4d st=%2d | pf %+.4f(%.4f) %+.4f %+.4f | raw %+.4f(%.4f) %+.4f %+.4f | p %+.4f(%.4f) %+.4f %+.4f"%(
        n,r["G"],st,r["pf"][0],r["pf_se"][0],r["pf"][1],r["pf"][2],r["raw"][0],r["raw_se"][0],r["raw"][1],r["raw"][2],
        r["p"][0],r["p_se"][0],r["p"][1],r["p"][2]))
    print("        cross pf %+.4f(R2 %.3f) raw %+.4f(R2 %.3f)"%(
        r["cross"]["pf"][0],r["cross"]["pf"][-1],r["cross"]["raw"][0],r["cross"]["raw"][-1]))
    print("        R2 pf/raw/p %.3f/%.3f/%.3f | varT3 %.4f meanT3 %.3f | add %.1e"%(
        r["R2"]["pf"],r["R2"]["raw"],r["R2"]["p"],r["varT3"],r["T3mean"],r["pf"][0]-(r["raw"][0]+r["p"][0])))

auto=json.load(open("logs/r1635_auto.json"))["rows"]
print("\nd=4 reference (R1635 auto): tot = single-predictor (total) effect, par = three-predictor")
tab4={}
for k in sorted(auto, key=lambda s:int(s)):
    n=int(k); r=auto[k]
    tab4[n]=dict(G=r["graphs"],steps=r["steps"],tot=r["tot"],par=r["par"],r2=r["r2"])
    print("  n=%2d G=%4d st=%3d | tot pf %+.4f raw %+.4f p %+.4f | par pf %+.4f raw %+.4f p %+.4f | R2 %.3f/%.3f/%.3f"%(
        n,r["graphs"],r["steps"],r["tot"]["pf"][0],r["tot"]["raw"][0],r["tot"]["p"][0],
        r["par"]["pf"][0],r["par"]["raw"][0],r["par"]["p"][0],r["r2"]["pf"],r["r2"]["raw"],r["r2"]["p"]))

print("\nratio |b3(p)/b3(raw)| (three-predictor)")
for n in sorted(res3):
    print("  d=3 n=%2d : %.3f"%(n,abs(res3[n]["p"][0]/res3[n]["raw"][0])))
for n in sorted(tab4):
    print("  d=4 n=%2d : %.3f"%(n,abs(tab4[n]["par"]["p"][0]/tab4[n]["par"]["raw"][0])))

print("\nhomogeneity: overdispersion and effect modification per sd of baseline")
het={}
for tag,p in (("d4","logs/r1642a_het.json"),("d4far","logs/r1642a_het_far.json"),("d3","logs/r1642a_het_d3.json")):
    for blk in json.load(open(p)):
        het.setdefault(tag,{})[blk["n"]]=blk["out"]
        for lab in ("log X_pf","log X_raw","log p"):
            o=blk["out"][lab]
            print("  %-5s n=%2d %-10s sd/se %.2f | mod T3_0 %+.4f+-%.4f T4_0 %+.4f lamn_0 %+.4f logX_0 %+.4f+-%.4f"%(
                tag,blk["n"],lab,o["overdisp"],o["mod"]["coef"][1],o["mod"]["se"][1],o["mod"]["coef"][2],
                o["mod"]["coef"][3],o["mod"]["coef"][4],o["mod"]["se"][4]))

print("\nd=3 share a^2 Var(T3)/exc_pf  (exc from R1626/R1627 series)")
exc3={16:0.00654,20:0.00732,24:0.00917,28:0.01121}
for n in sorted(res3):
    a=res3[n]["pf"][0]; v=res3[n]["varT3"]; e=exc3[n]
    print("  n=%2d a^2Var=%.5f exc=%.5f share=%.3f"%(n,a*a*v,e,a*a*v/e))

json.dump(dict(d3=res3,d4=tab4,het=het), open("logs/r1643a_summary.json","w"))
print("\nsaved logs/r1643a_summary.json")
