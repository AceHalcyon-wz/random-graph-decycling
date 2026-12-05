# -*- coding: utf-8 -*-
# r1925: per-overlap profile of E[X^2] mass (which sector carries the second moment?)
import numpy as np, math, json, time
from scipy.special import gammaln as LG
def profile(d,n,m):
    tot=LG(d*n+1.0)-(d*n/2.0)*math.log(2.0)-LG(d*n/2.0+1.0)
    lnC=lambda a,b: LG(a+1.0)-LG(b+1.0)-LG(a-b+1.0)
    ss=[];vals=[]
    for s in range(max(0,2*m-n),m+1):
        N1,N2,N3,N4=d*(m-s),d*s,d*(m-s),d*(n-2*m+s)
        if N4<0: continue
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
        ss.append(s); vals.append(lnN+lcx-tot)
    ss=np.array(ss); vals=np.array(vals)
    mx=vals.max(); lnEX2=mx+math.log(np.exp(vals-mx).sum())
    s=m; N2=d*m; N4=d*(n-m); e44=(N4-N2)/2.0
    lc=LG(N2+1.0)+LG(N4+1.0)-LG(N2+1.0)-(e44*math.log(2.0)+LG(e44+1.0))
    lnEX=lnC(n,m)+lc-tot
    return ss,vals,lnEX2,lnEX
jobs=[(4,1.0/3.0,[1500,3000]),(3,0.40,[1600,3200])]
out=[]
for d,rho,ns in jobs:
    for n in ns:
        m=int(round(rho*n)); t=time.time()
        ss,vals,lnEX2,lnEX=profile(d,n,m)
        wx=np.exp(vals-vals.max()); wx/=wx.sum()
        sig=ss/float(m)
        # report coarse bins of sigma with mass
        nb=20
        print('=== d=%d n=%d m=%d ratio-1=%.8f  (%.1fs)'%(d,n,m,math.exp(lnEX2-2*lnEX)-1,time.time()-t),flush=True)
        # top mass location
        k=int(wx.argmax())
        cum=np.cumsum(wx)
        print('  argmax sigma=%.4f (s=%d) mass=%.4f ; sigma*(m/n)=%.4f'%(sig[k],ss[k],wx[k],(m*m/n)/m),flush=True)
        for lo in range(nb):
            a,b=lo/nb,(lo+1)/nb
            sel=(sig>=a)&(sig<b)
            if sel.any():
                mm=wx[sel].sum()
                if mm>1e-12:
                    print('   sigma in [%.2f,%.2f) mass=%.4g  lnexcess=%.4f'%(a,b,mm,float(vals[sel].max()-vals.max())),flush=True)
        out.append(dict(d=d,rho=rho,n=n,m=m,ratio_minus1=float(math.exp(lnEX2-2*lnEX)-1),
                        sigma_hat=float(sig[k]),mass_hat=float(wx[k]),
                        ss=ss.tolist(),vals=[float(v-vals.max()) for v in vals]))
json.dump(out,open('logs/r1925_profile.json','w'))
print('done')
