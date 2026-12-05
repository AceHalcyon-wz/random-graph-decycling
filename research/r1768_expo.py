
import math, sys
sys.stdout.reconfigure(encoding='utf-8')
def rinf(d):
    al=d/(2*d-2); be=1-al
    return -( d*be*math.log(2) + d*al*math.log(d*al) - d*al + (d/2)*math.log(d/2) - d/2 - al*math.log(al) + al - d*math.log(d) + d )
def H(x): return -x*math.log(x)-(1-x)*math.log(1-x)
print('rinf check:', rinf(3), rinf(4), rinf(5), rinf(6))
a={3:0.08055,4:0.10500,5:0.11383,6:0.12014}
lam={3:0.0458,4:0.0595,5:0.0646,6:0.0691}
print(' d  alpha    b     beta   a_d     lam_d   a/lam   H(b)    rinf    H-rinf   H-rinf-a')
for d in [3,4,5,6]:
    al=d/(2*d-2); b=1-al
    beta=2-2/d
    print('%2d %.4f %.4f  %.4f %.5f %.5f %.4f  %.5f %.5f %.5f %+.5f'%(d,al,b,beta,a[d],lam[d],a[d]/lam[d],H(b),rinf(d),H(b)-rinf(d),H(b)-rinf(d)-a[d]))
