# r1899: analytic 1/k correction of the u-law (marked EGF; Puiseux arithmetic in w=sqrt(u))
import sympy as sp
from fractions import Fraction as Fr

class Pz(dict):
    def __add__(s,o):
        o=Pz(o) if isinstance(o,Pz) else Pz({Fr(0):sp.sympify(o)})
        r=Pz(s)
        for e,c in o.items(): r[e]=r.get(e,sp.Integer(0))+c
        return r
    def __radd__(s,o): return s.__add__(o)
    def __sub__(s,o): return s+(-1)*o
    def __mul__(s,o):
        if not isinstance(o,Pz): o=Pz({Fr(0):sp.sympify(o)})
        r=Pz()
        for e1,c1 in s.items():
            for e2,c2 in o.items():
                e=e1+Fr(e2); r[e]=r.get(e,sp.Integer(0))+c1*c2
        return r
    def __rmul__(s,o): return s.__mul__(o)
    def __neg__(s): return Pz({e:-v for e,v in s.items()})
def lead(f):
    e=min(f.keys()); return e,f[e]
def invp(f,order=10):
    e0,c0=lead(f); r=Pz({k-e0:v/c0 for k,v in f.items() if k!=e0})
    res=Pz({Fr(0):sp.Integer(1)}); term=res
    for j in range(1,order+1):
        term=term*r; res=res+((-1)**j)*term
    return Pz({e-e0:v/c0 for e,v in res.items()})
def powp(f,a,order=10):
    a=sp.Rational(a) if not isinstance(a,sp.Basic) else a
    e0,c0=lead(f); r=Pz({k-e0:v/c0 for k,v in f.items() if k!=e0})
    res=Pz({Fr(0):sp.Integer(1)}); term=res
    for j in range(1,order+1):
        term=term*r; res=res+sp.binomial(a,j)*term
    return Pz({e*a+e0*a:v*c0**a for e,v in res.items()})

def build(d,y,NW=6):
    def cn(n):
        return -(sp.binomial(d-2+n,n)/sp.Integer(d-1)**n - sp.binomial(d-2+n-1,n-1)/sp.Integer(d-1)**(n-1))
    a1=sp.sqrt(sp.Integer(2*(d-1))/sp.Integer(d-2)); a2=-sp.Integer(2*d)/sp.Integer(3*(d-2))
    ai={1:a1,2:a2}
    for n in range(3,NW+1):
        an=sp.Symbol('an%d'%n); ai[n]=an
        eps=Pz({Fr(k):sp.sympify(v) for k,v in ai.items()})
        uu=Pz({Fr(0):sp.Integer(0)}); epw=Pz({Fr(0):sp.Integer(1)})
        for m in range(2,NW+2):
            epw=epw*eps; cc=cn(m)
            if cc!=0: uu=uu+cc*epw
        eq=sp.expand(uu.get(Fr(n+2),sp.Integer(0)))
        sol=sp.solve(sp.Eq(eq,0),an); assert len(sol)==1,(n,sol)
        ai[n]=sp.nsimplify(sol[0])
    eps=Pz({Fr(k):sp.sympify(v) for k,v in ai.items()})
    B=(sp.Rational(1,d-2))*(Pz({Fr(0):sp.Integer(1)})+(-1)*eps)
    oneB=B+Pz({Fr(0):sp.Integer(1)})
    yB=B+Pz({Fr(0):y})
    eta=(d-2)*eps*invp(Pz({Fr(0):sp.Integer(d-1)})-eps)
    x=sp.Rational(2**d,d)*(Pz({Fr(0):sp.Integer(1)})-eps)*powp(oneB,-(d-1))
    Bhat=x*sp.Rational(d,2**d)*powp(yB,d-1)*invp(eta)
    Cu=x*sp.Rational(d*(d-1),2**d)*(powp(yB,d-2)+(d-2)*powp(oneB,d-3)*Bhat)
    Fm=Cu*invp(powp(eta,sp.Rational(3,2)))
    Ff=invp(powp(eta,sp.Rational(1,2)))
    return Fm,Ff,eta

def analyze(d,order=2):
    y=sp.symbols('y')
    Fm,Ff,eta=build(d,y)
    e0=min(Fm.keys()); e0f=min(Ff.keys())
    b=[Fm.get(e0+Fr(i),sp.Integer(0)) for i in range(order+1)]
    bf=[Ff.get(e0f+Fr(i),sp.Integer(0)) for i in range(order+1)]
    al=[(e0+Fr(i))/2 for i in range(order+1)]; be=[(e0f+Fr(i))/2 for i in range(order+1)]
    print('d=%d e0=%s e0f=%s  al=%s be=%s'%(d,e0,e0f,[str(a) for a in al],[str(b_) for b_ in be]),flush=True)
    n=[b[i]/sp.gamma(-al[i]) for i in range(order+1)]
    dn=[bf[i]/sp.gamma(-be[i]) for i in range(order+1)]
    s1=[al[i]*(al[i]+1)/2 for i in range(order+1)]
    s1f=[be[i]*(be[i]+1)/2 for i in range(order+1)]
    n[2]=n[2]+n[0]*s1[0]; dn[2]=dn[2]+dn[0]*s1f[0]
    # rewrite gammas in terms of gamma(3/4) and kappa = Gamma(1/4)/(4 Gamma(3/4))
    g3=sp.gamma(sp.Rational(3,4)); kap=sp.symbols('kappa')
    subs={sp.gamma(sp.Rational(1,4)):4*kap*g3, sp.gamma(sp.Rational(3,4)):g3,
          sp.gamma(sp.Rational(5,4)):kap*g3, sp.gamma(-sp.Rational(1,4)):-4*g3,
          sp.gamma(-sp.Rational(3,4)):-sp.Rational(16,3)*kap*g3}
    n0,n1,n2=[sp.simplify(v.subs(subs)) for v in n]
    d0,d1,d2=[sp.simplify(v.subs(subs)) for v in dn]
    A0=sp.simplify(n0/d0); A1=sp.simplify(n1/d0-n0*d1/d0**2)
    A2=sp.simplify(n2/d0-n0*d2/d0**2-n1*d1/d0**2+n0*d1**2/d0**3)
    return A0,A1,A2,kap

ok=True
for d in (3,4,5,6):
    A0,A1,A2,kap=analyze(d)
    y=sp.symbols('y')
    A0f=sp.simplify(A0-((1+(d-2)*y)/sp.Integer(d-1))**(d-1))
    print('  d=%d  A0-Bingen = %s'%(d,sp.factor(A0f)),flush=True)
    print('  d=%d  A1 = %s'%(d,sp.factor(sp.simplify(A1))),flush=True)
    print('  d=%d  A2 = %s'%(d,sp.factor(sp.simplify(A2))),flush=True)
    kapn=sp.Float(0.739668779797)
    A2n=sp.simplify(A2.subs(kap,kapn))
    vals=[float(A2n.subs(y,u)) for u in range(d)]
    print('  d=%d  A2(u=0..%d) = %s   sum=%.3e'%(d,d-1,[round(v,6) for v in vals],sum(vals)),flush=True)
