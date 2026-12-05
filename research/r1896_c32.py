# r1896: c_{3/2} closed form (careful bookkeeping) + numeric check vs exact series
import sympy as sp, json, math
from mpmath import mp, mpf, sqrt, gamma, binomial
mp.dps=50
KAP=gamma(mpf(1)/4)/(4*gamma(mpf(3)/4))
d=sp.symbols('d',positive=True)
c2=(d-2)/(2*(d-1)); c3=(d*(d-2))/(3*(d-1)**2); c4=((d+1)*d*(d-2))/(8*(d-1)**3)
a1=sp.sqrt(2*(d-1)/(d-2)); a2=-2*d/(3*(d-2))
a3=-sp.simplify((c2*a2**2+3*c3*a1**2*a2+c4*a1**4)/(2*c2*a1))
h1=sp.simplify((a2+a1**2/(d-1))/a1); h2=sp.simplify((a3+2*a1*a2/(d-1)+a1**3/(d-1)**2)/a1)
cc=sp.simplify((d-2)/(d-1)*a1)
A1=-h1/2; A2=sp.simplify(3*h1**2/8-h2/2)
k=sp.symbols('kappa',positive=True)
def gam(j):
    jj=sp.Integer(j)
    C2=jj*(jj-1)/2; C3=jj*(jj-1)*(jj-2)/6
    D3=(sp.Rational(3,2)*h1*C2*cc**2+sp.Rational(1,8)*jj*cc*h1**2-sp.Rational(1,2)*jj*cc*h2-C3*cc**3)
    D3o=k*(sp.Rational(5,4)*D3)+k*sp.Rational(5,32)*jj*cc
    D2o=sp.Rational(-3,4)*(C2*cc**2-jj*cc*h1/2)
    b1o=k*h1/2
    b2o=sp.Rational(-3,4)*A2+sp.Rational(-3,32)
    D1o=k*jj*cc
    return sp.simplify(D3o-D2o*b1o-D1o*b2o+D1o*b1o**2)
g1=sp.factor(sp.simplify(gam(1))); g2=sp.factor(sp.simplify(gam(2)))
c32=sp.factor(sp.simplify(g1/2+g2/4))
print('gamma1 =',g1); print('gamma2 =',g2); print('c32 =',c32)
kp=0.7396687798
tbl={}
for dd in range(3,11):
    v=float(sp.N(c32.subs({d:dd,k:kp}))); v1=float(sp.N(g1.subs({d:dd,k:kp}))); v2=float(sp.N(g2.subs({d:dd,k:kp})))
    tbl[dd]=(v1,v2,v); print('%2d g1=%+.7f g2=%+.7f c32=%+.7f'%(dd,v1,v2,v))
json.dump({'g1':str(g1),'g2':str(g2),'c32':str(c32),'values':tbl},open('logs/r1896_c32.json','w'),indent=1,default=str)
# numeric exact-series check
def hcoef(j,dd,p):
    if p<j: return mpf(0)
    s=mpf(0)
    for t in range(0,p-j+1):
        m=p-j-t
        s+=binomial(mpf(1)/2-j,t)*(binomial(2*m,m)/mpf(4)**m)*mpf(dd-2)**m
    return mpf(dd-1)**j*s
def hcoefF(dd,p):
    s=mpf(0)
    for t in range(0,p+1):
        m=p-t
        s+=binomial(mpf(1)/2,t)*(binomial(2*m,m)/mpf(4)**m)*mpf(dd-2)**m
    return s
def V(j,dd,kk):
    n1=kk*(dd-1); s=mpf(0)
    if j=='F':
        for p in range(kk,0,-1):
            h=hcoefF(dd,p)
            if h: s+=p*h*math.comb(n1,kk-p)
    else:
        for p in range(kk,j-1,-1):
            h=hcoef(j,dd,p)
            if h: s+=p*h*math.comb(n1,kk-p)
    return s
print()
for dd,ks in [(3,[200,400,800,1600]),(4,[100,200,400,800]),(5,[100,200,400])]:
    c=sqrt(mpf(2)*(dd-2)/(dd-1)); h1n=-c*(dd-3)/(3*(dd-2))
    B1=(mpf(3)/8-KAP**2/2)*c*h1n; B2=2*B1-mpf(3)/8*c**2*2
    print('d=%d predicted c32=%+.6f gamma1=%+.6f gamma2=%+.6f'%(dd,tbl[dd][2],tbl[dd][0],tbl[dd][1]),flush=True)
    for kk in ks:
        V0=V('F',dd,kk); R1=V(1,dd,kk)/V0; R2=V(2,dd,kk)/V0
        t=1/sqrt(kk)
        C1=((R1-1)*sqrt(kk)-(KAP*c+B1*t))*kk
        C2=((R2-1)*sqrt(kk)-(2*KAP*c+B2*t))*kk
        print('   k=%4d C1_est=%+.6f  C2_est=%+.6f'%(kk,float(C1),float(C2)),flush=True)
