# -*- coding: utf-8 -*-
# r2013_cd_table.py : c_d 闭式的 d 表、beta^CM(d)、pf 悬崖解析定位
import math
def H(p):
    return -p*math.log(p)-(1-p)*math.log(1-p) if 0<p<1 else 0.0
def cd(d):
    rho=d/(2.0*d-2.0)
    lz=math.log(d)+(d-1)*math.log(d-1)-(d-2)*math.log(d-2)
    return H(rho)+(d-2)*rho*math.log((d-2)*rho)+rho*math.log(rho)-0.5*d*math.log(d)+rho*lz
def rinf(d):
    a=d/(2.0*d-2.0); b=(d-2)/(2.0*d-2.0)
    return -(d*b*math.log(2)+d*a*math.log(d*a)-d*a+0.5*d*math.log(0.5*d)-0.5*d-a*math.log(a)+a-d*math.log(d)+d)
print(' d      c_d        h(d)      beta^CM=h-c_d     z_inf')
for d in range(3,15):
    c=cd(d); h=H((d-2)/(2.0*d-2)) - rinf(d)
    z=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
    print('%2d  %+10.6f  %+10.6f  %+10.6f  %.6f'%(d,c,h,h-c,z))
# zero crossings by bisection on continuous d
def f(d): return (H((d-2)/(2.0*d-2))-rinf(d)) - cd(d)
for lo,hi,name in ((3.0,6.0,'beta^CM(d)'),):
    a,b=lo,hi
    fa=f(a)
    for _ in range(200):
        m=0.5*(a+b)
        if (f(a)<0)==(f(m)<0): a=m
        else: b=m
    print('%s zero at d*=%.6f'%(name,0.5*(a+b)))
# c_d zero crossing
def g(d): return cd(d)
a,b=4.0,6.0
for _ in range(200):
    m=0.5*(a+b)
    if (g(a)<0)==(g(m)<0): a=m
    else: b=m
print('c_d zero at d*=%.6f'%(0.5*(a+b)))
# also verify d=4 with alternate numeric via direct formula check
print('c4=',cd(4),'c3=',cd(3),'limit beta4=',0.287682-cd(4),'beta3=',0.434911-cd(3))
