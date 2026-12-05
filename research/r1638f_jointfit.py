import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
E=json.load(open("logs/r1634b_ext.json"))
HI=json.load(open("logs/r1631g_hi_table.json"))
FAR=json.load(open("logs/r1628h_kappa_d4.json"))
ns=sorted([int(k) for k in E["T"] if k.isdigit()])
S=[("A",  np.array([[n, E["T"][str(n)]["kappa"]] for n in ns],float)),
   ("hi", np.array([[r["n"], r["kappa"]] for r in HI],float)),
   ("far",np.array([[r["n"], r["kappa"]] for r in FAR],float))]
xs=np.concatenate([s[1][:,0] for s in S]); ys=np.concatenate([s[1][:,1] for s in S])
idx=np.concatenate([np.full(len(s[1]),i) for i,s in enumerate(S)])
M=len(S); N=len(ys)
def fit(floor, xs, ys, idx):
    best=None
    for p in np.arange(0.6,2.61,0.005):
        cols=[(idx==i)*xs**(-p) for i in range(M)]
        if floor: cols=[np.ones_like(xs)]+cols
        X=np.column_stack(cols)
        b,*_=np.linalg.lstsq(X,ys,rcond=None); r=ys-X@b; s=float(r@r)
        if best is None or s<best[0]: best=(s,p,b)
    return best
for floor in (False, True):
    s,p,b=fit(floor,xs,ys,idx)
    print("\n=== joint floor=%s  N=%d  rms=%.4f"%(floor,N,math.sqrt(s/N)))
    if floor: print("  c=%.4f  p=%.3f  amps=%s"%(b[0],p,np.round(b[1:],4)))
    else: print("  p=%.3f  amps=%s"%(p,np.round(b,4)))
    rng=np.random.default_rng(7); cs=[]; ps=[]
    for _ in range(300):
        sel=np.concatenate([rng.integers(0,N,1)*0 + np.arange(0,0)]) # placeholder
        keep=[]
        for i in range(M):
            ii=np.where(idx==i)[0]; keep.append(rng.choice(ii,size=len(ii),replace=True))
        kk=np.concatenate(keep)
        ss,pp,bb=fit(floor,xs[kk],ys[kk],idx[kk])
        ps.append(pp)
        if floor: cs.append(bb[0])
    print("  bootstrap p=%.3f +- %.3f"%(p,float(np.std(ps,ddof=1))), end="")
    if floor: print(" ; c=%.4f +- %.4f"%(b[0],float(np.std(cs,ddof=1))))
    else: print()
    json.dump(dict(floor=floor,c=(float(b[0]) if floor else 0.0),p=float(p),
                   amps=[float(v) for v in (b[1:] if floor else b)],
                   rms=math.sqrt(s/N), sse=s,
                   cse=(float(np.std(cs,ddof=1)) if floor else None), pse=float(np.std(ps,ddof=1))),
              open("logs/r1638f_joint_%s.json"%("floor" if floor else "power"),"w"))
print("\nper-series residuals at floor model:")
s,p,b=fit(True,xs,ys,idx)
pred=b[0]+np.array([b[1+i] for i in idx])*xs**(-p)
for i,(name,v) in enumerate(S):
    m=idx==i
    print("  %-4s rms=%.4f  max|r|=%.4f"%(name,float(np.std(ys[m]-pred[m])),float(np.max(np.abs(ys[m]-pred[m])))))
print("\nextrapolation (floor fit): ", {n: round(float(b[0]+b[1]*n**(-p)),4) for n in (60,100,200,400)})
s2,p2,b2=fit(False,xs,ys,idx)
print("pure power (amps differ per batch, far amp): ", {n: round(float(b2[2]*n**(-p2)),4) for n in (60,100,200,400)})
