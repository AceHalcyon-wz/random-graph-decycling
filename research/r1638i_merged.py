import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
HI=json.load(open("logs/r1631g_hi_table.json"))
RK=json.load(open("logs/r1638h_runkappa.json"))
hi={int(r["n"]):r["kappa"] for r in HI}
series=[]
for n in (21,24,27,30,33,36,39,42,45,48,51):
    if n in (36,39,42,45,48,51):
        series.append((n, RK[str(n)]["mean"], RK[str(n)]["sd"], RK[str(n)]["nb"]))
    else:
        series.append((n, hi[n], None, 1))
print("run-level merged series:")
for n,v,sd,nb in series: print("  n=%2d kappa=%.4f%s"%(n,v,(" (run-level, %d runs, sd %.4f)"%(nb,sd)) if nb>1 else " (single run hi)"))
xs=np.array([s[0] for s in series],float); ys=np.array([s[1] for s in series],float)
def fitpow(xs,ys):
    A=np.column_stack([np.ones_like(xs),np.log(xs)]); b,*_=np.linalg.lstsq(A,np.log(ys),rcond=None)
    r=ys-np.exp(A@b); return float(b[1]), float(r@r)
def fitfloor(xs,ys):
    best=None
    for p in np.arange(0.5,3.01,0.005):
        X=np.column_stack([np.ones_like(xs),xs**(-p)]); c,*_=np.linalg.lstsq(X,ys,rcond=None)
        r=ys-X@c; s=float(r@r)
        if best is None or s<best[0]: best=(s,p,c)
    return best
p,sse=fitpow(xs,ys); print("\npure power: p=%+.3f rms=%.4f"%(p,math.sqrt(sse/len(xs))))
s,pf,c=fitfloor(xs,ys); print("floor: c=%.4f a=%.3f p=%.3f rms=%.4f"%(c[0],c[1],pf,math.sqrt(s/len(xs))))
# bootstrap: for each n, draw a run mean from its runs (approx normal with sd) ; for single runs add hi bootstrap se
se={21:0.0090,24:0.0090,27:0.0080,30:0.0096,33:0.0087}
rng=np.random.default_rng(23); ps=[]; cs=[]
for _ in range(400):
    yy=[]
    for (n,v,sd,nb) in series:
        if sd is None: yy.append(v+rng.normal(0,se.get(n,0.01)))
        else: yy.append(v+rng.normal(0,sd/math.sqrt(nb)))
    yy=np.array(yy)
    pp,ss=fitpow(xs,yy); ps.append(pp)
    ss2,pp2,cc2=fitfloor(xs,yy); cs.append(cc2[0])
print("bootstrap (run-level): p=%.3f +- %.3f ; floor c=%.4f +- %.4f"%(p,float(np.std(ps,ddof=1)),c[0],float(np.std(cs,ddof=1))))
print("extrapolation: ", {n:round(float(c[0]+c[1]*n**(-pf)),4) for n in (60,100,200)}, " pure power:", {n:round(float(math.exp(math.log(ys[0])+p*math.log(n/xs[0]))),4) for n in (60,100,200)})
json.dump(dict(series=series,p=p,sse=sse,floor=dict(c=float(c[0]),a=float(c[1]),p=float(pf),rms=math.sqrt(s/len(xs))),
               cse=float(np.std(cs,ddof=1)),pse=float(np.std(ps,ddof=1))), open("logs/r1638i_merged.json","w"))
print("saved")
