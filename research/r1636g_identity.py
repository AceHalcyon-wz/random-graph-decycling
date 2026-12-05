import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E = json.load(open("logs/r1634b_ext.json"))

def num(d): return math.sqrt(max(1-d["R2r"],0)*max(1-d["R2p"],0))

print("=== identity check: kappa =? (1-|A|) - |B|  (same-sign regime) ===")
worst=0.0; signs=set()
for st in ("T","T+l","T+6","T+6l","ALL"):
    D=E[st]
    for n in sorted([k for k in D if k.isdigit()], key=int):
        d=D[n]; A=d["A"]; B=d["B"]; k=d["kappa"]
        signs.add((st, A>0, B>0))
        res=k-((1-abs(A))-abs(B))
        worst=max(worst,abs(res))
print("  sign combos (set,A>0,B>0):", sorted(signs))
print("  max |kappa - (D_A - |B|)| over all sets & n =", "%.2e"%worst)

D=E["T+6l"]; ns=sorted([int(k) for k in D if k.isdigit()])
rows=[]
for n in ns:
    d=D[str(n)]; A=d["A"]; B=d["B"]; s=num(d); k=d["kappa"]
    rows.append(dict(n=n,kappa=k,DA=1-abs(A),B=abs(B),s=s,rB=abs(B)/(1-abs(A)),rhoE=d["rhoE"],R2r=d["R2r"],R2p=d["R2p"]))
print("\n n   kappa   D_A     |B|     |B|/D_A  s       rhoE")
for r in rows:
    print(" %2d  %.4f  %.4f  %.4f  %.4f   %.4f  %+.3f"%(r["n"],r["kappa"],r["DA"],r["B"],r["rB"],r["s"],r["rhoE"]))

def expfit(pairs):
    x=np.array([p[0] for p in pairs],float); y=np.log(np.array([p[1] for p in pairs],float))
    A=np.column_stack([np.ones_like(x),x]); b,*_=np.linalg.lstsq(A,y,rcond=None)
    res=y-A@b; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A)
    return b[0],b[1],math.sqrt(cov[1,1])
aDA,bDA,seDA=expfit([(r["n"],r["DA"]) for r in rows])
ak,bk,sek=expfit([(r["n"],r["kappa"]) for r in rows])
print("\nexp fits: D_A = exp(%.3f %+.4f n)  i.e. half-life %.1f  (se_b %.4f)"%(aDA,bDA,math.log(2)/abs(bDA),seDA))
print("          kappa= exp(%.3f %+.4f n)  half-life %.1f  (se_b %.4f)"%(ak,bk,math.log(2)/abs(bk),sek))
late=[(r["n"],r["B"]) for r in rows if r["n"]>=42]
aL,bL,seL=expfit(late)
print("          |B| (n>=42) = exp(%.3f %+.4f n)  se %.4f  ==> essentially flat"% (aL,bL,seL))
B0=math.exp(aL+bL*51)
print("          |B|(51) fit value %.4f"%B0)
nstar=51+math.log((math.exp(aDA+bDA*51))/B0)/(-bDA)
print("          crossing n* (|B|=D_A): %.0f"%nstar)
print("\npredictions (T+6l): D_A(n)=exp(%.3f%+.4f n), |B|=%.4f, kappa=D_A-|B|"%(aDA,bDA,B0))
for n in (54,60,66,72,84,96,120):
    DA=math.exp(aDA+bDA*n); print("  n=%3d  D_A=%.4f  |B|=%.4f  kappa_pred=%.4f  |B|/D_A=%.2f"%(n,DA,B0,DA-B0,B0/DA))
print("\n=== d=3 (r1629a_geo.json) ===")
G3=json.load(open("logs/r1629a_geo.json"))
for key in sorted([k for k in G3 if k.startswith("3_")], key=lambda z:int(z.split('_')[1])):
    d=G3[key]; s=num(d); B=s*d["rhoE"]; DA=1-abs(d["A"])
    print("  n=%s kappa=%.4f D_A=%.4f |B|=%.4f  residual=%.1e  |B|/D_A=%.4f"%(key.split('_')[1],d["kappa"],DA,abs(B),d["kappa"]-(DA-abs(B)),abs(B)/DA))
json.dump(dict(worst=worst,rows=rows,fitDA=[aDA,bDA,seDA],fitK=[ak,bk,sek],fitB=late and [aL,bL,seL],B0=B0,nstar=nstar),open("logs/r1636g_identity.json","w"))
print("\nsaved logs/r1636g_identity.json")
