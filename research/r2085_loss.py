from math import log, factorial
from fractions import Fraction
pts=[(3,4,3,Fraction(1)),(4,6,4,Fraction(11,16)),(3,8,6,Fraction(985)),(4,9,6,Fraction(7375,288))]
S={ (3,3):1,(4,4):3,(3,6):10880,(4,6):71820 }
for d,n,k,W in pts:
    M=(d-2)*k
    MW=factorial(M)*W
    s=S[(d,k)]
    loss=log(float(MW)/s)
    lead=(n-k)*log(factorial(d))
    print('d=%d n=%2d k=%2d M=%2d W=%.6f M!W=%.6g S=%d loss=%.4f lead=(n-k)ln(d!)=%.4f resid=%.4f'%(
        d,n,k,M,float(W),float(MW),s,loss,lead,loss-lead))
print()
for d in range(3,13):
    zc=factorial(d-2)*((d-2)/(d-1))**(d-2)
    zi=(d-2)**(d-2)/(d*(d-1)**(d-1))
    print('d=%2d z_c=%.9f z_inf=%.9f ratio=%.15f'%(d,zc,zi,zc/(factorial(d)*zi)))
