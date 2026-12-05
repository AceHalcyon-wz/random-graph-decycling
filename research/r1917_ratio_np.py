# r1917: optimized exact CM RAW ratio for large n (numpy logsumexp), to settle the asymptote
import numpy as np, math, json, time
try:
    from scipy.special import gammaln as LG
    HAVE_SCIPY=True
except Exception:
    HAVE_SCIPY=False
    LG=np.vectorize(math.lgamma)
def ratio(d,n):
    m=n//3
    tot=LG(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG(d*n/2.0+1.0)
    lnC=lambda a,b: LG(a+1.0)-LG(b+1.0)-LG(a-b+1.0)
    # single
    e22=(d*(n-m)-d*m)//2
    lns=LG(d*m+1.0)+LG(d*(n-m)+1.0)-LG(d*m+1.0)-(e22*math.log(2.0)+LG(e22+1.0))
    lnEX=lnC(n,m)+lns-tot
    logs=[]
    for s in range(m+1):
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        need=N1+N2+N3-N4
        xlo=max(0,-(-need//2)); xhi=min(N1,N3)
        if xhi<xlo: continue
        x=np.arange(xlo,xhi+1,dtype=np.float64)
        e44=(N4-N1-N2-N3+2*x)/2.0
        lc=(LG(N1+1.0)+LG(N2+1.0)+LG(N3+1.0)+LG(N4+1.0)
            -LG(x+1.0)-LG(N1-x+1.0)-LG(N2+1.0)-LG(N3-x+1.0)
            -(e44*math.log(2.0)+LG(e44+1.0)))
        mx=lc.max(); lcx=mx+math.log(np.exp(lc-mx).sum())
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        logs.append(lnN+lcx-tot)
    logs=np.array(logs); mx=logs.max()
    lnEX2=mx+math.log(np.exp(logs-mx).sum())
    return lnEX, math.exp(lnEX2-2.0*lnEX)
out=[]
for n in [48,96,600,1200,1800,2400,3600,4800,6000,7200,9600]:
    t=time.time(); lnEX,r=ratio(4,n)
    out.append((n,r)); print('n=%5d  lnEX=%.4f  ratio-1=%.9f  (%.1fs)'%(n,lnEX,r-1,time.time()-t),flush=True)
json.dump(out,open('logs/r1917_ratio_big2.json','w'))
# fits
ns=np.array([o[0] for o in out],float); ys=np.array([o[1]-1 for o in out],float)
print('\n-- fit A + c*n^-p to last k points --')
for k in [4,5,6,7]:
    x=np.log(ns[-k:]); y=np.log(1.0-ys[-k:])  # if A=1
    b,a=np.polyfit(x,y,1); print('A=1 model, k=%d: p=%.3f c=%.3f'%(k,-b,math.exp(a)))
print('\n-- fit y = A + c*n^-1/2 --')
for k in [3,4,5]:
    X=np.column_stack([np.ones(k),ns[-k:]**-0.5])
    coef,res,_,_=np.linalg.lstsq(X,ys[-k:],rcond=None); print('k=%d A=%.5f c=%.4f'%(k,coef[0],coef[1]))
print('\n-- fit y = A + c*n^-1/2 + e*n^-1 --')
for k in [4,5,6,7]:
    X=np.column_stack([np.ones(k),ns[-k:]**-0.5,ns[-k:]**-1.0])
    coef,res,_,_=np.linalg.lstsq(X,ys[-k:],rcond=None); print('k=%d A=%.5f c=%.4f e=%.3f'%(k,coef[0],coef[1],coef[2]))
