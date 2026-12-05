import sys, math
sys.stdout.reconfigure(encoding='utf-8')
from math import log, exp
def terms(d):
    al=d/(2.0*d-2); b=1-al; C2=d*(d-1)/2.0
    self_=C2*(1-2*b)/(d*al)
    AA=C2*C2*(1-2*b)**2/(d*d*al*al)
    AB=2*C2*C2*b/(d*d*al)
    lam_cm=(d*d-1)/4.0
    return lam_cm, self_, AA, AB, lam_cm-(self_+AA+AB)
print(' d   lam_cm   self      AA        AB      lnR_inf    R_inf')
for d in range(3,15):
    lc,s,a,ab,lnR=terms(d)
    print('%2d  %8.4f %8.5f %9.5f %8.5f  %10.6f  %.6g'%(d,lc,s,a,ab,lnR,exp(lnR)))
# threshold d_R where lnR=0
lo,hi=4.0,5.0
for _ in range(200):
    mid=(lo+hi)/2
    if terms(mid)[4]>0: lo=mid
    else: hi=mid
print('d_R (R_inf=1) = %.10f'%lo)
# large-d asymptotics: lam_cond -> (d-1)^2/2 ; lnR -> -d^2/4+d-1/2
print('asymptotic check d=20: exact %.4f  asymp %.4f'%(terms(20)[4], -400/4+20-0.5))
# also: E_CM formula consistency vs asymptote for d=5,6 (1/n)lnE
sys.path.insert(0,'research')
import r1655_theory as T
H=lambda x:-x*log(x)-(1-x)*log(1-x)
for d in (4,5,6):
    print('--- d=%d  (1/n)ln E_CM vs H(b)-r_inf=%.6f'%(d,H(1-d/(2*d-2))-T.rinf(d)))
    for n in ([12,24,48,96] if d==4 else ([16,32,48,96] if d==5 else [15,30,45,90])):
        print('   n=%3d  E_CM=%.6g  (1/n)ln=%.6f'%(n,T.EX_CM(d,n),log(T.EX_CM(d,n))/n))
