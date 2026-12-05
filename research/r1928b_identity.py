# -*- coding: utf-8 -*-
# r1928b: symbolic identity with explicit nonzero terms
import sympy as sp
d,rho=sp.symbols('d rho',positive=True)
S=lambda X: X*sp.log(X)-X
# typical-overlap profile (sigma=rho, xi=d*rho^2)
N1=d*rho*(1-rho); N2=d*rho**2; N3=N1; N4=d*(1-rho)**2
e13=d*rho**2; e14=d*rho*(1-rho)-e13; e24=N2; e34=e14; e44=(N4-e14-e24-e34)/2
A=(S(N1)+S(N2)+S(N3)+S(N4))-S(e13)-S(e14)-S(e24)-S(e34)-(e44*sp.log(2)+S(e44))-(d/2)*sp.log(d)+d/2
# single condition (sigma=1, xi=0)
n2=d*rho; n4=d*(1-rho); E24=n2; E44=(n4-E24)/2
B=2*((S(n2)+S(n4))-S(E24)-(E44*sp.log(2)+S(E44))-(d/2)*sp.log(d)+d/2)
diff=sp.simplify(sp.expand_log(sp.expand(A-B),force=True))
print('difference =',diff)
for dd,rr in [(4,sp.Rational(1,3)),(3,sp.Rational(2,5)),(5,sp.Rational(1,5)),(6,sp.Rational(3,10)),(7,sp.Rational(3,14))]:
    print('d=%d rho=%s ->'%(dd,rr),sp.nsimplify(diff.subs({d:dd,rho:rr})))
# simplify each e44 etc for record
print('e44 typical =',sp.simplify(e44),' E44 single =',sp.simplify(E44))
