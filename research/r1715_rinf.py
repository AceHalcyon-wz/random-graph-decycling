
import sys,json,math
from math import lgamma,log,exp,log2
sys.stdout.reconfigure(encoding='utf-8')
def alpha(d): return d/(2*d-2)
def rate_n(d,n):
    k=d*n//(2*d-2); m=n-k
    if abs(k/n-alpha(d))>1e-12: return None
    lnp = d*m*log(2)+lgamma(d*k+1)+lgamma(d*n/2+1)-lgamma(k+1)-lgamma(d*n+1)
    return -lnp/n, lnp
def rate_inf(d):
    a=alpha(d); b=1-a
    val = d*b*log(2) + d*a*log(d*a) - d*a + (d/2)*log(d/2) - d/2 - a*log(a) + a - d*log(d) + d
    return -val
print('=== exact limit rates r_inf(d) and comparison with CLT body ===')
rows=[]
for d in range(3,13):
    a=alpha(d); b=1-a
    rinf=rate_inf(d)
    mean_excess=(d/2)*a*a-a      # (E X - k)/n
    var_n=(d/2)*a*a*(1-a)*(1-a)
    clt=mean_excess**2/(2*var_n)
    c_d=mean_excess/math.sqrt(var_n)
    rows.append(dict(d=d,alpha=a,b=b,rinf=rinf,clt=clt,ratio=rinf/clt,c_d=c_d,depth=math.sqrt(2*rinf)))
    print('d=%2d alpha=%.5f b=%.5f rinf=%.6f clt=%.6f ratio=%.5f c_d=%.5f sqrt2r=%.5f'%(d,a,b,rinf,clt,rinf/clt,c_d,math.sqrt(2*rinf)))
json.dump(rows,open('logs/r1712_rinf.json','w'))
print()
print('=== finite-n exact rates vs measured simple-graph rates (d=4) ===')
far=[r for r in json.load(open('logs/r1705_far_floor.json'))]
print('  n  rateCM(exact) rateSimple  R_n=p_simple/p_CM   lnC/n')
out=[]
for r in sorted(far,key=lambda z:z['n']):
    n=r['n']; d=4
    if (4*n)%6: continue
    rn=rate_n(4,n)
    if rn is None: continue
    rc=rn[0]; k=4*n//6; m=n-k; C=math.comb(n,m)
    rs=(log(C)-log(r['EX_raw']))/n
    Rn=exp((rc-rs)*n)
    out.append(dict(n=n,rateCM=rc,rateS=rs,Rn=Rn,EX=r['EX_raw']))
    print('%3d   %9.6f  %9.6f   %8.4f  %9.6f'%(n,rc,rs,Rn,log(C)/n))
json.dump(out,open('logs/r1713_Rn_d4.json','w'))
print()
print('=== d=3: exact vs measured ===')
d3raw={12:74.4,16:366.9,20:1872.5,24:9746.7,28:51546.5,32:275427.4,36:1480345.5,40:7918798.0}
out3=[]
for n in sorted(d3raw):
    if (3*n)%4: continue
    rn=rate_n(3,n)
    if rn is None: continue
    rc=rn[0]; k=3*n//4; m=n-k; C=math.comb(n,m)
    rs=(log(C)-log(d3raw[n]))/n
    Rn=exp((rc-rs)*n)
    out3.append(dict(n=n,rateCM=rc,rateS=rs,Rn=Rn,EX=d3raw[n]))
    print('%3d   %9.6f  %9.6f   %8.4f'%(n,rc,rs,Rn))
json.dump(out3,open('logs/r1714_Rn_d3.json','w'))
print()
print('=== check exact closed form vs R1619e paired-model p_e0 (independent impl) ===')
pe0={12:2.1376e-2,15:7.5157e-3,18:2.6414e-3,21:9.2810e-4,24:3.2606e-4,27:1.1454e-4}
for n,v in pe0.items():
    k=4*n//6; m=n-k
    lnp = 4*m*log(2)+lgamma(4*k+1)+lgamma(2*n+1)-lgamma(k+1)-lgamma(4*n+1)
    print('n=%2d closed=%.6e  R1619e=%.6e  ratio=%.9f'%(n,exp(lnp),v,exp(lnp)/v))
print()
print('=== 1/n fit of rate_n -> r_inf (d=4, d=3) ===')
import numpy as np
for d,ns in [(4,[120,150,180,240,300,420,600,900,1200]),(3,[120,160,200,240,300,400,600,800])]:
    xs=[];ys=[]
    for n in ns:
        rn=rate_n(d,n)
        if rn: xs.append(1.0/n); ys.append(rn[0])
    for deg in (1,2):
        A=np.array([[x**p for p in range(1,deg+1)] for x in xs]); c=np.linalg.lstsq(A,np.array(ys),rcond=None)[0]
        print('d=%d deg=%d  rinf_fit=%.7f  (analytic %.7f)  coefs=%s'%(d,deg,c[0],rate_inf(d),np.round(c[1:],5)))
