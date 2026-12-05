import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E=json.load(open("logs/r1634b_ext.json"))
SETS=["T","T+l","T+6","T+6l","ALL"]
ns=sorted([int(k) for k in E["T"] if k.isdigit()])
def PQ(d):
    g=math.sqrt(d["R2r"]*d["R2p"]); return 1-g, g*(1-abs(d["corrL"])), g
print("n   kappa   kmin_T kmin_l kmin_6 kmin_6l kmin_ALL  MAXKMIN  kappa-MAX  Q_ALL  P_ALL  B_ALL |A|_ALL")
rowsl=[]
for n in ns:
    K=[E[st][str(n)]["kmin"] for st in SETS]
    kap=E["ALL"][str(n)]["kappa"]
    P,Q,g=PQ(E["ALL"][str(n)])
    rowsl.append((n,kap,K,kap-max(K),P,Q,abs(E["ALL"][str(n)]["B"]),abs(E["ALL"][str(n)]["A"])))
    print("%2d %.4f  %s  %.4f  %.4f  %.4f %.4f %.4f"%(n,kap," ".join("%.4f"%x for x in K),max(K),kap-max(K),Q,P,abs(E["ALL"][str(n)]["B"])))
def fit(xs,ys):
    x=np.array(xs,float); lx=np.log(x); ly=np.log(np.array(ys,float))
    A=np.column_stack([np.ones_like(lx),lx]); b,*_=np.linalg.lstsq(A,ly,rcond=None)
    res=ly-A@b; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A)
    return float(b[1]), float(math.sqrt(cov[1,1]))
km=[max(r[2]) for r in rowsl]; gap=[r[3] for r in rowsl]
print()
print("kappa   ~ n^%+.3f +- %.3f"%fit(ns,[r[1] for r in rowsl]))
print("MAXKMIN ~ n^%+.3f +- %.3f"%fit(ns,km))
print("kappa-MAXKMIN ~ n^%+.3f +- %.3f"%fit(ns,gap))
print("KMIN per set:")
for j,st in enumerate(SETS):
    print("  %-5s ~ n^%+.3f +- %.3f"%(st,*fit(ns,[r[2][j] for r in rowsl])))
print()
print("ALL: P ~ n^%+.3f +- %.3f ; Q ~ n^%+.3f +- %.3f"%(*fit(ns,[r[4] for r in rowsl]),*fit(ns,[r[5] for r in rowsl])))
print("ratios kappa/MAXKMIN:", "/".join("%.2f"%(r[1]/max(r[2])) for r in rowsl))
json.dump(dict(ns=ns,rows=[dict(n=r[0],kappa=r[1],kmin=dict(zip(SETS,r[2])),kapmax=r[3],P=r[4],Q=r[5],B=r[6],A=r[7]) for r in rowsl]), open("logs/r1638a_PQsets.json","w"))
print("saved logs/r1638a_PQsets.json")
