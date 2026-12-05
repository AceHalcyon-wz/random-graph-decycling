# -*- coding: utf-8 -*-
import math
def H(p): return -p*math.log(p)-(1-p)*math.log(1-p)
def cd(d):
    rho=d/(2.0*d-2.0); lz=math.log(d)+(d-1)*math.log(d-1)-(d-2)*math.log(d-2)
    return H(rho)+(d-2)*rho*math.log((d-2)*rho)+rho*math.log(rho)-0.5*d*math.log(d)+rho*lz
def rinf(d):
    a=d/(2.0*d-2.0); b=(d-2)/(2.0*d-2.0)
    return -(d*b*math.log(2)+d*a*math.log(d*a)-d*a+0.5*d*math.log(0.5*d)-0.5*d-a*math.log(a)+a-d*math.log(d)+d)
def h(d): return H((d-2)/(2.0*d-2))-rinf(d)
for d in (15,20,30,50,100,200,500,1000,3000):
    print('d=%5d  h=%+12.6f  c_d=%+13.6f  beta=%9.6f'%(d,h(d),cd(d),h(d)-cd(d)))
# asymptotic expansion in 1/d guess
import itertools
print('beta approach: 0.1455(14) 0.1459?(15)')
