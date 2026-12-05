import sys
from mpmath import mp, mpf, sqrt, log, exp
mp.dps=40
sys.stdout.reconfigure(encoding='utf-8')
for d in [3,4,5]:
    Bs=mpf(1)/(d-2)
    Gp=lambda u: mpf(d)/2**d*(1+u)**(d-1)
    xf=lambda u: u/Gp(u)
    xs=xf(Bs)
    print('=== d=%d  B*=%.10f x*=%.12f ==='%(d,float(Bs),float(xs)))
    for eps in [mpf('1e-2'),mpf('1e-3'),mpf('1e-4'),mpf('1e-5'),mpf('1e-6')]:
        delta=Bs*eps
        B=Bs-delta
        x=xf(B)
        F=sqrt((1+B)/((d-2)*delta))
        val=F*(xs-x)**(mpf(1)/4)
        # also compare (xs-x) vs 0.5*xpp*delta^2 with xpp from finite difference
        from mpmath import diff
        xpp=diff(xf,Bs,2)
        print('  eps=%s  (xs-x)=%.6e  0.5|xpp|d^2=%.6e  F*(xs-x)^{1/4}=%.10f'%(
            eps,float(xs-x),float(abs(xpp)/2*delta**2),float(val)))
