import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
HI=json.load(open("logs/r1631g_hi_table.json"))
E=json.load(open("logs/r1634b_ext.json"))
ns=sorted([int(k) for k in E["T"] if k.isdigit()])
ser={"A(r1634a)":(ns,[E["T"][str(n)]["kappa"] for n in ns])}
if isinstance(HI,list) and HI and "kappa" in HI[0]:
    ser["hi(r1631f)"]=([int(r["n"]) for r in HI],[float(r["kappa"]) for r in HI])
F=json.load(open("logs/r1628h_kappa_d4.json"))
print("far type:",type(F).__name__, (list(F)[:6] if isinstance(F,dict) else len(F)))
cand=None
if isinstance(F,list) and F and isinstance(F[0],dict): cand=F
elif isinstance(F,dict):
    for k,v in F.items():
        if isinstance(v,list) and v and isinstance(v[0],dict) and "kappa" in v[0]: cand=v; break
if cand: ser["far(r1628)"]=([int(r["n"]) for r in cand],[float(r["kappa"]) for r in cand])
out={}
for name,(xs,ys) in ser.items():
    xs=np.array(xs,float); ys=np.array(ys,float)
    A=np.column_stack([np.ones_like(xs),np.log(xs)])
    b,*_=np.linalg.lstsq(A,np.log(ys),rcond=None); r=ys-np.exp(A@b); sse=float(r@r)
    best=None
    for p in np.arange(0.6,2.61,0.01):
        X=np.column_stack([np.ones_like(xs),xs**(-p)])
        c,*_=np.linalg.lstsq(X,ys,rcond=None); rr=ys-X@c; s=float(rr@rr)
        if best is None or s<best[0]: best=(s,p,c)
    s,p,c=best; n=len(xs)
    print("\n%s  points n=%d..%d (%d)"%(name,int(xs[0]),int(xs[-1]),n))
    print("  pure power: y=exp(%+.4f) n^(%+.4f)  SSE=%.3e rms=%.4f"%(b[0],b[1],sse,math.sqrt(sse/n)))
    print("  floor     : y=%.4f + %.4f n^(-%.2f)  SSE=%.3e rms=%.4f"%(c[0],c[1],p,s,math.sqrt(s/n)))
    rng=np.random.default_rng(11); cs=[]; ps=[]
    fitres=ys-(c[0]+c[1]*xs**(-p))
    for _ in range(400):
        yb=c[0]+c[1]*xs**(-p)+rng.choice(fitres,size=n,replace=True)
        bb=None
        for pp in np.arange(0.8,2.21,0.05):
            X=np.column_stack([np.ones_like(xs),xs**(-pp)])
            cc,*_=np.linalg.lstsq(X,yb,rcond=None); rr=yb-X@cc; ss=float(rr@rr)
            if bb is None or ss<bb[0]: bb=(ss,pp,cc)
        cs.append(bb[2][0]); ps.append(bb[1])
    cs=np.array(cs)
    print("  floor c = %.4f +- %.4f  (90%% CI [%.3f, %.3f])   p = %.2f +- %.2f"%(c[0],float(np.std(cs,ddof=1)),float(np.percentile(cs,5)),float(np.percentile(cs,95)),p,float(np.std(np.array(ps),ddof=1))))
    print("  n=100: power %.4f | floor %.4f ; n=200: power %.4f | floor %.4f"%(math.exp(b[0]+b[1]*math.log(100)), c[0]+c[1]*100**(-p), math.exp(b[0]+b[1]*math.log(200)), c[0]+c[1]*200**(-p)))
    out[name]=dict(pow=dict(a=float(b[0]),p=float(b[1]),sse=sse,rms=math.sqrt(sse/n)),floor=dict(c=float(c[0]),a=float(c[1]),p=float(p),sse=s,rms=math.sqrt(s/n),cse=float(np.std(cs,ddof=1)),lo=float(np.percentile(cs,5)),hi=float(np.percentile(cs,95)),pse=float(np.std(np.array(ps),ddof=1))),xs=xs.tolist(),ys=ys.tolist())
json.dump(out, open("logs/r1638e_floorfit.json","w"))
print("\nsaved logs/r1638e_floorfit.json")
