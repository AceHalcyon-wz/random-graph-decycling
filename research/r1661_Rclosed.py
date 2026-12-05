import sys
sys.stdout.reconfigure(encoding='utf-8')
import sympy as sp
d=sp.symbols('d', positive=True)
al=d/(2*d-2); b=1-al; C2=d*(d-1)/2
lam_cm=(d*d-1)/4
self_=C2*(1-2*b)/(d*al); AA=C2**2*(1-2*b)**2/(d**2*al**2); AB=2*C2**2*b/(d**2*al)
lnR=sp.simplify(lam_cm-(self_+AA+AB))
print('lnR_inf =', sp.factor(sp.together(lnR)))
print('as N/d^2 with N =', sp.factor(sp.together(lnR*d**2)))
N=sp.together(lnR*d**2)
print('N expanded:', sp.expand(sp.simplify(N)))
print('N factored:', sp.factor(sp.simplify(N)))
# roots
print('roots of lnR=0:', sp.solve(sp.numer(sp.together(lnR)), d))
# exact threshold
rts=[r for r in sp.solve(sp.numer(sp.together(lnR)),d) if r.is_real and r>4]
print('real root>4:', [sp.nsimplify(r) for r in rts], [float(r) for r in rts])
print('minimal polynomial:', sp.minimal_polynomial(rts[0],d) if rts else None)
# table exact
for dd in range(3,13):
    print(dd, sp.nsimplify(lnR.subs(d,dd)), float(lnR.subs(d,dd)))
