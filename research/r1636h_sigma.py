import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E = json.load(open("logs/r1634b_ext.json"))
def num(d): return math.sqrt(max(1-d["R2r"],0)*max(1-d["R2p"],0))
print("=== general identity: kappa = D_A - sigma*|B|, sigma=sign(A*B), D_A=1-|A| ===")
worst=0; cnt={}
for st in ("T","T+l","T+6","T+6l","ALL"):
    D=E[st]
    for n in sorted([k for k in D if k.isdigit()],key=int):
        d=D[n]; A=d["A"]; B=d["B"]; k=d["kappa"]; DA=1-abs(A)
        sig=1 if A*B>0 else -1
        cnt[(st,sig)]=cnt.get((st,sig),0)+1
        worst=max(worst,abs(k-(DA-sig*abs(B))))
print("  counts per (set,sigma):",cnt)
print("  max residual over 5 sets x 11 n =","%.2e"%worst)
print("\n=== d4 T+6l: sigma by n, and |B|/D_A ===")
D=E["T+6l"]; ns=sorted([int(k) for k in D if k.isdigit()])
print("  n  sigma  kappa   D_A     |B|    |B|/D_A")
for n in ns:
    d=D[str(n)]; A=d["A"]; B=d["B"]; DA=1-abs(A)
    sig=1 if A*B>0 else -1
    print("  %2d  %+d   %.4f  %.4f  %.4f  %.4f"%(n,sig,d["kappa"],DA,abs(B),abs(B)/DA))
print("\n  exponent of kappa vs D_A (n>=27, same-sign part):")
sub=[(n, D[str(n)]["kappa"], 1-abs(D[str(n)]["A"])) for n in ns if n>=27]
x=np.array([p[0] for p in sub],float)
for lab,idx in (("kappa",1),("D_A",2)):
    y=np.log([p[idx] for p in sub]); A=np.column_stack([np.ones_like(x),x]); b,*_=np.linalg.lstsq(A,y,rcond=None)
    res=y-A@b; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A)
    print("    %-5s b=%+.4f +- %.4f  half-life %.1f"%(lab,b[1],math.sqrt(cov[1,1]),math.log(2)/abs(b[1])))
print("\n=== d3 ===")
G3=json.load(open("logs/r1629a_geo.json"))
print("  n  sigma  kappa   D_A     |B|     residual")
for key in sorted([k for k in G3 if k.startswith("3_")], key=lambda z:int(z.split('_')[1])):
    d=G3[key]; s=num(d); B=s*d["rhoE"]; A=d["A"]; DA=1-abs(A)
    sig=1 if A*B>0 else -1
    print("  %2s  %+d   %.4f  %.4f  %.4f  %+.2e"%(key.split('_')[1],sig,d["kappa"],DA,abs(B),d["kappa"]-(DA-sig*abs(B))))
