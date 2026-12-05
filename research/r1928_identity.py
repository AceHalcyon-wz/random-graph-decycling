# -*- coding: utf-8 -*-
# r1928: symbolic Stirling-level identity Phi(rho,sigma=rho,xi=d*rho^2) - 2*Phi(rho,1,0) == 0
import sympy as sp
d,rho,sig,xi=sp.symbols('d rho sigma xi',positive=True)
def Phi(sigval,xival,rho_v=rho,d_v=d):
    nu1=rho_v*(1-sigval); nu2=sigval*rho_v; nu3=nu1; nu4=1-rho_v*(2-sigval)
    N1,N2,N3,N4=[d_v*nu1,d_v*nu2,d_v*nu3,d_v*nu4]
    e13=xival; e14=N1-xival; e24=N2; e34=N3-xival; e44=(N4-e14-e24-e34)/2
    S=lambda X: X*sp.log(X)-X
    return (S(N1)+S(N2)+S(N3)+S(N4))-S(e13)-S(e14)-S(e24)-S(e34)-(e44*sp.log(2)+S(e44))-(d_v/2)*sp.log(d_v)+d_v/2
A=Phi(rho,d*rho**2)          # typical overlap, xi=d*rho^2
B=2*Phi(sp.Integer(1),sp.Integer(0))
diff=sp.simplify(sp.expand_log(A-B,force=True))
print('simplified difference:',diff)
print('numeric check at d=4,rho=1/3:',float(diff.subs({d:4,rho:sp.Rational(1,3)})))
print('numeric check at d=3,rho=2/5:',float(diff.subs({d:3,rho:sp.Rational(2,5)})))
print('numeric check at d=5,rho=1/5:',float(diff.subs({d:5,rho:sp.Rational(1,5)})))
print('numeric check at d=6,rho=3/10:',float(diff.subs({d:6,rho:sp.Rational(3,10)})))
