# -*- coding: utf-8 -*-
import sys
import sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
x,y=sp.symbols('x y')
K=14
def ser(e): return sp.series(sp.expand(e),x,0,K+1).removeO()
def dcase(d):
    B=sp.Integer(0)
    for _ in range(80):
        Bn=ser(x*sp.Rational(d,2**d)*(1+B)**(d-1))
        if sp.expand(Bn-B)==0: break
        B=Bn
    oneB=ser(1+B)
    phi=ser(sp.Rational(d-1)*B/oneB)
    onemphi=ser(1-phi)
    Fser=ser(onemphi**sp.Rational(-1,2))
    # u-marked tree: Bhat = x*(d/2^d)*(y+B)^(d-1)/(1-phi)
    Bhat=ser(x*sp.Rational(d,2**d)*(y+B)**(d-1)/onemphi)
    Cu=ser(x*sp.Rational(d*(d-1),2**d)*((y+B)**(d-2) + (d-2)*oneB**(d-3)*Bhat))
    Fmark=ser(Cu/(2*onemphi**sp.Rational(3,2)))
    def coef(e,k): return sp.expand(sp.Poly(sp.expand(e),x).coeff_monomial(x**k)) if sp.expand(e)!=0 else sp.Integer(0)
    print('===== d=%d ====='%d)
    # check y=1 identity
    Fm1=sp.expand(Fmark.subs(y,1))
    ok=True
    for k in range(1,K+1):
        ck=sp.expand(sp.Poly(Fm1,x).coeff_monomial(x**k))
        cF=sp.expand(sp.Poly(Fser,x).coeff_monomial(x**k))
        if sp.simplify(ck-k*cF)!=0: ok=False; print('  y=1 IDENTITY FAIL k=%d: %s vs %s'%(k,ck,k*cF))
    print('  y=1 identity (mark & vertex count):',ok)
    # u-law from EGF vs DP exact
    DPlaw={3:{3:{0:sp.Rational(4,13),1:sp.Rational(5,13),2:sp.Rational(4,13),3:0},
              4:{0:sp.Rational(96,367),1:sp.Rational(175,367),2:sp.Rational(96,367),3:0},
              5:{0:sp.Rational(1280,4621),1:sp.Rational(2061,4621),2:sp.Rational(1280,4621),3:0},
              6:{0:sp.Rational(24050,83377),1:sp.Rational(35277,83377),2:sp.Rational(24050,83377),3:0},
              7:{0:sp.Rational(6,25),1:sp.Rational(13,25),2:sp.Rational(6,25),3:0}},
           4:{4:{0:sp.Rational(224,8361),1:sp.Rational(2000,8361),2:sp.Rational(3689,8361),3:sp.Rational(272,929),4:0},
              5:{0:sp.Rational(63136,2005583),1:sp.Rational(501184,2005583),2:sp.Rational(813807,2005583),3:sp.Rational(33024,105557),4:0},
              6:{0:sp.Rational(4879040,130115733),1:sp.Rational(10988840,43371911),2:sp.Rational(1501381,3942901),3:sp.Rational(42724600,130115733),4:0}}}
    for k in sorted(DPlaw.get(d,{}).keys()):
        ck=sp.Poly(Fmark,x).coeff_monomial(x**k)
        cF=sp.Poly(Fser,x).coeff_monomial(x**k)
        law=[]
        for u in range(0,d+1):
            pu=sp.simplify(sp.Poly(sp.expand(ck),y).coeff_monomial(y**u)/(k*cF))
            law.append(pu)
        dev=[sp.nsimplify(law[u]-DPlaw[d][k][u]) for u in range(d+1)]
        print('  k=%d EGF-law=%s'%(k,[sp.nsimplify(v) for v in law]))
        print('       dev=%s'%[sp.N(v,6) for v in dev])
dcase(4)
dcase(3)
