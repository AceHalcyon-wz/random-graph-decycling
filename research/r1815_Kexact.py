# -*- coding: utf-8 -*-
"""exact symbolic verification: ln K_3 = ln(3/sqrt7), ln K_4 = ln2 (rational saddle data only)"""
import sys, sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
cases={3: dict(b=sp.Rational(1,4), tau=sp.Rational(1,16), w=sp.Rational(3,16), sig=sp.Rational(9,16),
               rho=sp.Rational(27,16), r=sp.Rational(15,16), lam=sp.Rational(3,4), det=sp.Rational(7168,27)),
       4: dict(b=sp.Rational(1,3), tau=sp.Rational(1,9), w=sp.Rational(4,9), sig=sp.Rational(8,9),
               rho=sp.Rational(16,9), r=sp.Rational(4,3), lam=sp.Rational(4,9), det=sp.Rational(729,16))}
for d,c in cases.items():
    b,tau,w,sig,rho,r,lam,det=[c[x] for x in ('b','tau','w','sig','rho','r','lam','det')]
    phi=[b*(1-b), tau*(1-tau/b), (b-tau)*(1-2*b+tau)/(1-b), w*(1-w/sig)]
    lnK=(sp.log(2)-sp.Rational(1,2)*sum(sp.log(x) for x in phi)+sp.Rational(1,2)*sp.log(sig/(sig-w))
         +sp.Rational(1,2)*sp.log(rho/lam)-sp.Rational(1,2)*sp.log(det)-sp.log(d)+sp.log(b*(1-b)))
    K=sp.simplify(sp.exp(sp.simplify(sp.expand_log(lnK,force=True))))
    lnK_s=sp.simplify(sp.expand_log(lnK,force=True))
    print('d=%d  lnK = %s'%(d,sp.nsimplify(lnK_s)))
    print('      K  = %s  = %.20f'%(K,float(K)))
    if d==3:
        print('      K - 3/sqrt(7) =',sp.simplify(K-sp.Rational(3)/sp.sqrt(7)))
    else:
        print('      K - 2 =',sp.simplify(K-2))
    print()
