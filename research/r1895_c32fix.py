# r1895: corrected c_{3/2} derivation (b2 must include the s1^(0) piece of the unmarked term)
import sympy as sp
d=sp.symbols('d',positive=True)
c2=(d-2)/(2*(d-1)); c3=(d*(d-2))/(3*(d-1)**2); c4=((d+1)*d*(d-2))/(8*(d-1)**3)
a1=sp.sqrt(2*(d-1)/(d-2)); a2=-2*d/(3*(d-2))
a3=-sp.simplify((c2*a2**2+3*c3*a1**2*a2+c4*a1**4)/(2*c2*a1))
h1=sp.simplify((a2+a1**2/(d-1))/a1)
h2=sp.simplify((a3+2*a1*a2/(d-1)+a1**3/(d-1)**2)/a1)
cc=sp.simplify((d-2)/(d-1)*a1)
A1=-h1/2; A2=sp.simplify(3*h1**2/8-h2/2)
s1_0=sp.Rational(-3,32); s1_1=sp.Rational(5,32)
k=sp.symbols('kappa',positive=True)
def gam(j):
    jj=sp.Integer(j)
    C2=jj*(jj-1)/2; C3=jj*(jj-1)*(jj-2)/6
    D3tilde=sp.Rational(3,2)*h1*C2*cc**2+sp.Rational(1,8)*jj*cc*h1**2-sp.Rational(1,2)*jj*cc*h2-C3*cc**3
    D1over=-jj*cc                       # Delta1/fw0 = kappa*D1over
    a3b3=k*(sp.Rational(5,4)*D3tilde-sp.Rational(3,4)*D1over)  # rho3*D3tilde - rho1*s1_1*(Delta1/fw0), rho1=-kappa => +kappa*s1_1*D1over
    D2over=sp.Rational(-3,4)*(C2*cc**2-jj*cc*h1/2)
    b1over=k*h1/2
    b2over=sp.Rational(-3,4)*A2+s1_0
    return sp.simplify(a3b3-D2over*b1over+k*jj*cc*(b1over**2-b2over))
g1=sp.simplify(gam(1)); g2=sp.simplify(gam(2))
print('gamma1 =',sp.factor(sp.simplify(g1)))
print('gamma2 =',sp.factor(sp.simplify(g2)))
c32=sp.simplify(g1/2+g2/4)
print('c32 =',sp.factor(sp.simplify(c32)))
kp=0.7396687798
for dd in [3,4,5,6,7,8,9,10]:
    v=sp.N(c32.subs({d:dd,k:kp}))
    print(dd,'c32=%+.7f'%float(v),' g1=%+.7f g2=%+.7f'%(float(sp.N(g1.subs({d:dd,k:kp}))),float(sp.N(g2.subs({d:dd,k:kp})))))
