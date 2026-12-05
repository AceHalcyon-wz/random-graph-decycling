# -*- coding: utf-8 -*-
"""attempt closed form of ln K_d for general d (diagonal-saddle regime)"""
import sys, sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
d=sp.Symbol('d',positive=True)
b=(d-2)/(2*d-2)
tau=b**2
A=sp.sqrt(4*(d-1)**2+d**2*(d-2)**2)
w=d/(2*(d-1)**2)*(A/2-(d-1))
sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
phi1=b*(1-b); phi2=tau*(1-tau/b); phi3=(b-tau)*(1-2*b+tau)/(1-b); phi4=w*(1-w/sig)
# Hessian numerically via finite differences of Psi is not symbolic; instead use the identity
#   det H = phi''_tau * Psi_ww  with Psi_ww from second derivative; easier: differentiate symbolically.
T,We=sp.symbols('tau w',positive=True)
bb=sp.Symbol('bb',positive=True)
sigS=sp.Symbol('dd')*(bb-T)
H=lambda x: -x*sp.log(x)-(1-x)*sp.log(1-x)
dd=sp.Symbol('dd',positive=True)
PsiD=None
# build Psi with symbolic dd, bb expressed later: do it directly with d
sigD=d*(b-T); rhD=d*(1-2*b+T); rD=2*sigD+d*T-2*We; llD=rhD-rD
Psi=H(b)+b*H(T/b)+(1-b)*H((b-T)/(1-b))+2*sigD*H(We/sigD)+(We*sp.log(We)-We)+rhD*H(rD/rhD)+rD*sp.log(rD)-rD+llD/2*(sp.log(llD)-1)-d/2*(sp.log(d)-1)
Ptt=sp.diff(Psi,T,2); Pww=sp.diff(Psi,We,2); Ptw=sp.diff(Psi,T,1,We,1)
det=sp.simplify((Ptt*Pww-Ptw**2).subs({T:tau,We:w}))
lnK=(sp.log(2) - sp.Rational(1,2)*(sp.log(phi1)+sp.log(phi2)+sp.log(phi3)+sp.log(phi4))
    + sp.Rational(1,2)*sp.log(sig/(sig-w)) + sp.Rational(1,2)*sp.log(rho/lam)
    - sp.Rational(1,2)*sp.log(sp.Abs(det)) - sp.log(d) + sp.log(b*(1-b)))
print('det =',sp.simplify(det))
lnKs=sp.simplify(sp.expand_log(lnK,force=True))
print()
print('lnK_d =',lnKs)
print()
for dv in [3,sp.Rational(7,2),4]:
    val=lnKs.subs(d,dv)
    print('d=%s : lnK=%s  K=%.15f'%(dv,sp.nsimplify(sp.simplify(val)),float(sp.exp(sp.simplify(val)))))
