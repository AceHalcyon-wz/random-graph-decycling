# -*- coding: utf-8 -*-
"""R1659 (3): closed form for K_d = lim ratio^CM via Laplace prefactor at the diagonal saddle."""
import sys, sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, log, sqrt, pi, nstr
mp.dps=40
def solve_d(dval):
    d=sp.Rational(dval) if isinstance(dval,int) else sp.nsimplify(dval)
    a=sp.Rational(d,1)/(2*sp.Rational(d,1)-2); b=1-a
    tau=b**2
    w=sp.Rational(d,1)/(2*(sp.Rational(d,1)-1)**2)*(sp.sqrt(4*(sp.Rational(d,1)-1)**2+sp.Rational(d,1)**2*(sp.Rational(d,1)-2)**2)/2-(sp.Rational(d,1)-1))
    return sp.nsimplify(sp.simplify(w))
for dnum in [3,4]:
    d=sp.Integer(dnum); a=sp.Rational(d,2*d-2); b=1-a; tau=b**2
    w=sp.Rational(d,2*(d-1)**2)*(sp.sqrt(4*(d-1)**2+d**2*(d-2)**2)/2-(d-1))
    sigma=d*(b-tau); rho=d*(1-2*b+tau); r=2*sigma+d*tau-2*w; lam=rho-r
    print('d=%d  b=%s tau=%s w=%s sigma=%s rho=%s r=%s lam=%s'%(dnum,b,tau,sp.nsimplify(w),sigma,rho,r,lam))
    # Psi as symbolic function of tau,w
    T,We=sp.symbols('tau w',positive=True)
    bb=sp.Rational(b); dd=sp.Integer(d)
    sig=dd*(bb-T); rh=dd*(1-2*bb+T); rr=2*sig+dd*T-2*We; ll=rh-rr
    H=lambda x: -x*sp.log(x)-(1-x)*sp.log(1-x)
    Psi=(H(bb)+bb*H(T/bb)+(1-bb)*H((bb-T)/(1-bb))+2*sig*H(We/sig)+(We*sp.log(We)-We)
         +rh*H(rr/rh)+rr*sp.log(rr)-rr+ll/2*(sp.log(ll)-1)-dd/2*(sp.log(dd)-1))
    W=sp.nsimplify(w)
    Htau2=sp.simplify(sp.diff(Psi,T,2).subs({T:tau,We:W}))
    Hww=sp.simplify(sp.diff(Psi,We,2).subs({T:tau,We:W}))
    Htw=sp.simplify(sp.diff(Psi,T,1,We,1).subs({T:tau,We:W}))
    det=sp.simplify(Htau2*Hww-Htw**2)
    print('   Hess: %.10f %.10f %.10f  det=%s = %.10f'%(float(Htau2),float(Htw),float(Hww),det,float(det)))
    # ln K_d
    lnC = (-sp.Rational(1,2)*(sp.log(2*sp.pi*bb*(1-bb))+sp.log(2*sp.pi*tau*(1-tau/bb))
            +sp.log(2*sp.pi*(bb-tau)*(1-2*bb+tau)/(1-bb))+sp.log(2*sp.pi*W*(1-W/sig)))
           +sp.Rational(1,2)*sp.log(sig/(sig-W))+sp.Rational(1,2)*sp.log(rh/ll))
    lnK = lnC + sp.log(2*sp.pi) - sp.Rational(1,2)*sp.log(sp.Abs(det)) - sp.log(sp.Rational(d)/(4*sp.pi*bb*(1-bb)))
    val=sp.nsimplify(sp.simplify(lnK))
    print('   lnC = %s'%sp.simplify(lnC))
    print('   lnK_d = %s   numeric=%.15f'%(sp.simplify(lnK),float(lnK)))
    K=float(sp.exp(sp.simplify(lnK)))
    print('   K_d = %.12f   (ln2=%.12f, lnK-ln2=%.3e)'%(K,float(sp.log(2)),float(sp.simplify(lnK))-float(sp.log(2))))
    # try to identify: is exp(lnK) simple?
    mpk=mp.e**mpf(str(float(sp.simplify(lnK))))
    print('   mp K=%.20f  ; lnK/ln2=%.12f ; lnK/ln(sqrt(2))=%.12f'%(mpk, float(sp.simplify(lnK))/float(sp.log(2)), float(sp.simplify(lnK))/float(sp.log(2)/2)))
    print()
