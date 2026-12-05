# r1898: analytic 1/k correction of the u-law (marked EGF, Puiseux arithmetic in w=sqrt(u))
import sympy as sp
from fractions import Fraction as F

class Pz(dict):
    def __add__(s,o):
        r=Pz(s)
        for e,c in o.items(): r[e]=r.get(e,0)+c
        return r
    def __mul__(s,o):
        r=Pz()
        for e1,c1 in s.items():
            for e2,c2 in o.items(): r[e1+e2]=r.get(e1+e2,0)+c1*c2
        return r
    def __rmul__(s,c): return Pz({e:c*v for e,v in s.items()})
    def __neg__(s): return Pz({e:-v for e,v in s.items()})

def const(c): return Pz({F(0):c})
def var(e=1,c=1): return Pz({F(e):c})
def inv(s,order=6):
    keys=sorted(s.keys()); e0=keys[0]; c0=s[e0]
    t=Pz({e-e0:c/c0 for e,c in s.items()})   # constant 1
    # 1/t = sum (-(t-1))^j
    u=Pz({F(0):sp.Integer(0)}); term=const(sp.Integer(1)); res=const(sp.Integer(1))
    for j in range(1,order+1):
        term=term*(Pz({e:v for e,v in t.items() if e!=0})*(-1) if False else Pz({e:v for e,v in t.items() if e!=0}))*(sp.Integer(-1))
        res=res+term
    return Pz({e-e0:v/c0 for e,v in res.items()})

def pows(s,alpha,order=8):
    # s = leading term times (1+r); return s**alpha, alpha sympy/rational
    keys=sorted(s.keys()); e0=keys[0]; c0=s[e0]
    r=Pz({e-e0:c/c0 for e,c in s.items() if e!=e0})
    a=sp.Rational(alpha) if not isinstance(alpha,sp.Basic) else alpha
    res=const(sp.Integer(1)); term=const(sp.Integer(1))
    for j in range(1,order+1):
        term=term*r
        res=res+term*sp.binomial(a,j)
    return Pz({e*a+e0*0+v*a for e,v in Pz({k*a:v for k,v in res.items()}).items()}) if False else Pz({e*a+ (e0*a): v*c0**a for e,v in res.items()})

def clean(s):
    return Pz({e:sp.simplify(v) for e,v in s.items() if sp.simplify(v)!=0})

def build(d,y,kap,NW=6):
    w=var(1)
    # eps = a1 w + a2 w^2 + a3 w^3  (a1,a2 from R1667; a3 from R1669)
    c2=(d-2)/sp.Integer(2*(d-1)); c3=d*(d-2)/sp.Integer(3)*(1/sp.Integer((d-1)**2)); c4=(d+1)*d*(d-2)/sp.Integer(8)*(1/sp.Integer((d-1)**3))
    a1=sp.sqrt(sp.Integer(2*(d-1))/sp.Integer(d-2)); a2=-sp.Integer(2*d)/sp.Integer(3*(d-2))
    a3=-sp.simplify((c2*a2**2+3*c3*a1**2*a2+c4*a1**4)/(2*c2*a1))
    # more eps coefficients by series reversion: solve u(eps)=w^2 order by order
    # u = sum_{n>=2} cn eps^n
    def cn(n):
        # c_n = -[C(d-2+n,n)/(d-1)^n - C(d-2+n-1,n-1)/(d-1)^(n-1)]
        from math import comb
        dnum=d
        return -(sp.binomial(dnum-2+n,n)/sp.Integer(d-1)**n - sp.binomial(dnum-2+n-1,n-1)/sp.Integer(d-1)**(n-1))
    edict={1:a1,2:a2,3:a3}
    # determine a4..a6 by requiring u(eps(w)) = w^2 up to w^6
    eps=Pz({F(k):v for k,v in edict.items()})
    ai={1:a1,2:a2,3:a3}
    for n in range(4,NW+2):
        # u = sum_{m>=2} cm eps^m; coefficient of w^{n+2} must vanish (since u=w^2 has no w^{n+2} for n>=4)
        # solve linear in a_{n}: u contributes c2*2*a1*a_n at w^{n+2}? plus c2*(eps^2 part) etc.
        # do it numerically-symbolically: build eps with unknown a_n, expand u, take coeff
        an=sp.Symbol('an')
        eps_t=Pz({F(k):v for k,v in ai.items()}); eps_t[F(n)]=an
        uu=Pz({F(0):sp.Integer(0)})
        ep=eps_t
        for m in range(2,NW+3):
            ep=ep*eps_t if m>2 else eps_t*eps_t
            coef=cn(m)
            if coef!=0: uu=uu+coef*ep
        # coefficient at w^{n+2}
        e=uu.get(F(n+2),sp.Integer(0))
        sol=sp.solve(sp.Eq(sp.expand(e),0),an)
        assert len(sol)==1,(n,sol)
        ai[n]=sp.nsimplify(sol[0])
        eps=Pz({F(k):v for k,v in ai.items()})
    eps=Pz({F(k):v for k,v in ai.items()})
    B=(const(sp.Integer(1))-eps)*(1/sp.Integer(d-2))
    oneB=B+const(sp.Integer(1))
    yB=B+const(y)
    eta=(d-2)*eps*inv((d-1)-eps)
    x=(sp.Integer(2**d)/sp.Integer(d))*(const(sp.Integer(1))-eps)*pows(oneB,-sp.Integer(d-1))
    Bhat=x*(sp.Integer(d)/sp.Integer(2**d))*pows(yB,d-1)*inv(eta)
    Cu=x*(sp.Integer(d*(d-1))/sp.Integer(2**d))*(pows(yB,d-2)+(d-2)*pows(oneB,d-3)*Bhat)
    Fm=Cu*inv(pows(eta,sp.Rational(3,2)))
    F=F_fun=inv(pows(eta,sp.Rational(1,2)))
    return dict(Fm=clean(Fm),F=clean(F),eta=eta,eps=eps)

def analyze(d):
    y,kap=sp.symbols('y kappa')
    r=build(d,y,kap)
    Fm,Ff=r['Fm'],r['F']
    exps=sorted(Fm.keys())
    print('d=',d,'Fm exponents',exps[:6],flush=True)
    expsF=sorted(Ff.keys()); print('  F exponents',expsF[:4],flush=True)
    e0Fm=exps[0]; e0F=expsF[0]
    def term_coef(pz,e0,NAME):
        # returns coefficients for u^{alpha_i}, i=0..2 : alpha=(e0+i)/2
        out=[]
        for i in range(3):
            e=e0+F(i)
            out.append(pz.get(e,sp.Integer(0)))
        return out
    b=term_coef(Fm,e0Fm,'Fm'); bf=term_coef(Ff,e0F,'F')
    al=[(e0Fm+F(i))/2 for i in range(3)]; be=[(e0F+F(i))/2 for i in range(3)]
    # coefficient: k^{-alpha-1}/Gamma(-alpha)*(1+s1/k), s1=a(a-1)/2, a=-alpha
    def ncoef(beta_i,alpha_i):
        a=-alpha_i; gam=sp.gamma(a)
        return beta_i/gam, (a*(a-1)/2)
    n=[];d_=[]
    for i in range(3):
        bi,(al_i)=b[i],al[i]; ai_=-al_i; g=sp.gamma(ai_); s1=(ai_*(ai_-1)/2)
        n.append(bi/g); if s1!=0: pass
        bi2,ai2=bf[i],be[i]; ai2_=-ai2; g2=sp.gamma(ai2_); s12=(ai2_*(ai2_-1)/2)
        d_.append(bi2/g2)
    # fold s1 corrections into index 2 (k^{-1} part): n_2 += b_0*s1_0/gamma0 ; d_2 += bf_0*s1_0^F/gamma0^F
    ai0=-al[0]; ai0F=-be[0]
    n[2]=n[2]+b[0]*((ai0*(ai0-1)/2))/sp.gamma(ai0)
    d_[2]=d_[2]+bf[0]*((ai0F*(ai0F-1)/2))/sp.gamma(ai0F)
    n0,n1,n2=n; d0,d1,d2=d_
    # P = (n0+n1 t+n2 t^2)/(d0+d1 t+d2 t^2), t=k^{-1/2}
    one=sp.Integer(1)
    A0=sp.simplify(n0/d0)
    A1=sp.simplify(n1/d0-n0*d1/d0**2)
    A2=sp.simplify(n2/d0-n0*d2/d0**2-n1*d1/d0**2+n0*d1**2/d0**3)
    return sp.simplify(A0),sp.simplify(A1),sp.simplify(A2),kap
for d in (3,4,5):
    A0,A1,A2,kap=analyze(d)
    y=sp.symbols('y')
    print('  A0 =',sp.factor(A0),flush=True)
    print('  A1 =',sp.simplify(A1),flush=True)
    print('  A2 =',sp.factor(sp.simplify(A2)),flush=True)
