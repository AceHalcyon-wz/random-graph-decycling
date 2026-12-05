import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E = json.load(open("logs/r1634b_ext.json"))
def P_Q(d):
    g = math.sqrt(d["R2r"]*d["R2p"])
    P = 1-g
    Q = g*(1-abs(d["corrL"]))
    return P,Q,g
print("=== d4 A-block, T+6l : D_A = P + Q ; P=1-sqrt(R2r R2p), Q=g*(1-|corrL|) ===")
D=E["T+6l"]; ns=sorted([int(k) for k in D if k.isdigit()])
print("  n   D_A     P       Q       g      corrL   |B|     kappa   P/Q")
for n in ns:
    d=D[str(n)]; P,Q,g=P_Q(d)
    print("  %2d  %.4f  %.4f  %.4f  %.4f  %+.4f  %.4f  %.4f  %.2f"%(n,1-abs(d["A"]),P,Q,g,d["corrL"],abs(d["B"]),d["kappa"],P/Q))
def fit(xs,ys,logx=True):
    x=np.array(xs,float); y=np.log(np.array(ys,float))
    A=np.column_stack([np.ones_like(x), np.log(x) if logx else x])
    b,*_=np.linalg.lstsq(A,y,rcond=None); res=y-A@b; s2=res@res/(len(x)-2); cov=s2*np.linalg.inv(A.T@A)
    return b, math.sqrt(cov[1,1])
xs=[n for n in ns]
for lab,f in (("D_A",lambda d:1-abs(d["A"])),("P",lambda d:P_Q(d)[0]),("Q",lambda d:P_Q(d)[1]),
              ("1-|corrL|",lambda d:1-abs(d["corrL"])),("1-R2p",lambda d:1-d["R2p"]),("1-R2r",lambda d:1-d["R2r"])):
    ys=[f(D[str(n)]) for n in xs]
    b,se=fit(xs,ys,True); b2,se2=fit(xs,ys,False)
    print("  %-10s power %+.3f+-%.3f   exp %+.4f+-%.4f/n (half %.0f)"%(lab,b[1],se,b2[1],se2,math.log(2)/abs(b2[1])))
print("\n=== d3 ===")
G3=json.load(open("logs/r1629a_geo.json"))
print("  n    D_A     P       Q      g      corrL   |B|     kappa")
for key in sorted([k for k in G3 if k.startswith("3_")],key=lambda z:int(z.split('_')[1])):
    d=G3[key]; P,Q,g=P_Q(d); B=math.sqrt(max(1-d["R2r"],0)*max(1-d["R2p"],0))*d["rhoE"]
    print("  %2s  %.4f  %.4f  %.4f  %.4f  %+.4f  %.4f  %.4f"%(key.split('_')[1],1-abs(d["A"]),P,Q,g,d["corrL"],abs(B),d["kappa"]))
print("\nprediction inputs: D_A(51)=%.4f P=%.4f Q=%.4f |B|=%.4f kappa=%.4f"%(
  1-abs(D["51"]["A"]), *P_Q(D["51"]), abs(D["51"]["B"]), D["51"]["kappa"]))
