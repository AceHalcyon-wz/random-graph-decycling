# -*- coding: utf-8 -*-
import sympy as sp
d=sp.symbols('d',positive=True)
a=d/(2*d-2); b=1-a
tau=b**2
sig=d*(b-tau); rho=d*(1-2*b+tau); A=rho-d*tau
w=(-A+sp.sqrt(A**2+4*sig**2))/2
r=2*sig+d*tau-2*w; lam=rho-r
H=lambda x: -x*sp.log(x)-(1-x)*sp.log(1-x)
PSI = (H(b)+b*H(tau/b)+(1-b)*H((b-tau)/(1-b)) + 2*sig*H(w/sig) + (w*sp.log(w)-w)
       + rho*H(r/rho) + r*sp.log(r)-r + sp.Rational(1,2)*lam*(sp.log(lam)-1) - sp.Rational(1,2)*d*(sp.log(d)-1))
RINF = -(d*b*sp.log(2) + d*a*sp.log(d*a) - d*a + sp.Rational(1,2)*d*sp.log(d/2) - sp.Rational(1,2)*d
         - a*sp.log(a) + a - d*sp.log(d) + d)
DIFF = sp.simplify(PSI - 2*(H(b)-RINF))
print('DIFF simplified:'); sp.pprint(DIFF)
print()
num = sp.simplify(sp.expand_log(sp.simplify(DIFF), force=True))
print('expand_log:'); sp.pprint(sp.simplify(num))
print()
# numeric check at several d
f=sp.lambdify(d, DIFF, 'mpmath')
import mpmath as mp
mp.mp.dps=30
for dv in [3,3.5,4,4.3828070398738,4.7,5,6,10]:
    print('d=%.10f  DIFF=%s'%(dv, mp.nstr(f(mp.mpf(dv)),20)))
