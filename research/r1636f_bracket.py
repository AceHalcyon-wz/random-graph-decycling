import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E = json.load(open("logs/r1634b_ext.json"))
D = E["T+6l"]
ns = sorted([int(k) for k in D if k.isdigit()])
print("n    kappa   D_A=1-|A|  |B|     s      UB=D_A+s   kappa/UB  kmin")
rows=[]
for n in ns:
    d=D[str(n)]; A=d["A"]; B=d["B"]; s=math.sqrt(max(1-d["R2r"],0)*max(1-d["R2p"],0))
    DA=1-abs(A); UB=DA+s; k=d["kappa"]; kmin=d.get("kmin")
    rows.append((n,k,DA,abs(B),s,UB,k/UB,kmin))
    print("%2d  %.4f   %.4f    %.4f  %.4f  %.4f    %.3f    %.4f"%(n,k,DA,abs(B),s,UB,k/UB,kmin or float('nan')))
def wls(x,y,se=None):
    x=np.array(x,float); y=np.array(y,float)
    w=np.ones_like(y) if se is None else 1/np.array(se,float)**2
    A=np.column_stack([np.ones_like(x),np.log(x)])
    W=np.diag(w); beta=np.linalg.solve(A.T@W@A, A.T@W@y)
    res=y-A@beta; cov=np.linalg.inv(A.T@W@A)*(res@W@res)/(len(x)-2)
    return beta, np.sqrt(np.diag(cov))
print("\nfits (ln y = a + b ln n):")
for label, y in (("kappa",[r[1] for r in rows]), ("D_A",[r[2] for r in rows]), ("s",[r[4] for r in rows]), ("UB",[r[5] for r in rows])):
    b,se = wls([r[0] for r in rows], y)
    print("  %-6s b=%+.3f+-%.3f  (a=%.3f)"%(label,b[1],se[1],b[0]))
print("\nexp-rate fits (ln y = a + b n):")
for label, idx in (("kappa",1),("D_A",2),("s",4),("UB",5)):
    x=np.array([r[0] for r in rows],float); y=np.log([r[idx] for r in rows])
    A=np.column_stack([np.ones_like(x),x]); beta,*_=np.linalg.lstsq(A,y,rcond=None)
    res=y-A@beta; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A); se=math.sqrt(cov[1,1])
    print("  %-6s b=%+.4f+-%.4f per n   (half-life in n: %.1f)"%(label,beta[1],se,math.log(2)/abs(beta[1]) if beta[1] else float('inf')))
print("\n1-R2p sequence:", ["%.3f"%(1-D[str(n)]["R2p"]) for n in ns])
print("\nd=3 rows from r1629a_geo.json:")
G3=json.load(open("logs/r1629a_geo.json"))
for k in sorted(G3, key=lambda z: (int(z.split('_')[0]) if '_' in z else 0, int(z.split('_')[1]) if '_' in z else 0)):
    if not k.startswith("3_"): continue
    d=G3[k]
    need=("R2r","R2p","rhoE")
    if not all(x in d for x in need): print("  ",k,sorted(d)[:12]); continue
    s=math.sqrt(max(1-d["R2r"],0)*max(1-d["R2p"],0)); B=s*d["rhoE"]
    print("  n=%s kappa=%.4f DA=%.4f s=%.4f rhoE=%+.3f B=%+.4f UB=%.4f"%(k.split('_')[1],d["kappa"],1-abs(d["A"]),s,d["rhoE"],B,1-abs(d["A"])+s))
