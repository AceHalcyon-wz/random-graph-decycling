# -*- coding: utf-8 -*-
"""K_d closed form: high-precision evaluation from exact rational saddle data."""
import sys
from mpmath import mp, mpf, log, sqrt, pi, exp, nstr, pslq
mp.dps=50
sys.stdout.reconfigure(encoding='utf-8')
cases={
 3: dict(b=mpf(1)/4, tau=mpf(1)/16, w=mpf(3)/16, sig=mpf(9)/16, rho=mpf(27)/16, r=mpf(15)/16, lam=mpf(3)/4, det=mpf(7168)/27),
 4: dict(b=mpf(1)/3, tau=mpf(1)/9, w=mpf(4)/9, sig=mpf(8)/9, rho=mpf(16)/9, r=mpf(4)/3, lam=mpf(4)/9, det=mpf(729)/16),
}
for d,c in cases.items():
    b=c['b']; tau=c['tau']; w=c['w']; sig=c['sig']; rho=c['rho']; r=c['r']; lam=c['lam']; det=c['det']
    lnC2 = -( log(2*pi*b*(1-b)) + log(2*pi*tau*(1-tau/b)) + log(2*pi*(b-tau)*(1-2*b+tau)/(1-b)) + log(2*pi*w*(1-w/sig)) )
    lnC = lnC2/2 + log(sig/(sig-w))/2 + log(rho/lam)/2
    cE  = log(mpf(d)/(4*pi*b*(1-b)))/2
    lnK = lnC + log(2*pi) - log(det)/2 - 2*cE
    K   = exp(lnK)
    print('d=%d  lnC=%.20f  cE=%.20f  lnK=%.25f'%(d,float(lnC),float(cE),float(lnK)))
    print('      K=%.20f'%float(K))
    print('      lnK - ln2 = %.6e    K/2=%.20f'%(float(lnK-log(2)),float(K/2)))
    # candidates
    cands={'ln2':log(2),'ln(3/2)':log(mpf(3)/2),'ln(4/3)':log(mpf(4)/3),'ln(pi/2)':log(pi/2),'ln(2/sqrt(pi))':log(2/sqrt(pi)),
           'ln(3sqrt3/2pi)':log(3*sqrt(3)/(2*pi)),'ln(9/8)':log(mpf(9)/8),'ln(8pi/9)':log(8*pi/9)}
    for nm,val in cands.items():
        print('        vs %-16s diff=%+.6e'%(nm,float(lnK-val)))
    print()
