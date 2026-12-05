# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
def mk(d):
    Bs=1.0/(d-2)
    Gp=lambda z:(d/2)*((1+z)/2)**(d-1)
    Gpp=lambda z:(d*(d-1)/4)*((1+z)/2)**(d-2)
    xs=Bs/Gp(Bs)
    def solveB(x):
        lo,hi=0.0,Bs
        for _ in range(300):
            m=0.5*(lo+hi)
            if x*Gp(m)-m>0: lo=m
            else: hi=m
        return 0.5*(lo+hi)
    return Bs,xs,lambda x: x*Gpp(solveB(x))
for d in (3,4,5,6,7):
    Bs,xs,phi=mk(d)
    c_form=math.sqrt(2.0*(d-2)/(d-1))
    vals=[]
    for eps in (1e-6,1e-8):
        x=xs*(1-eps); vals.append((1.0-phi(x))/math.sqrt(eps))
    print('d=%d B*=%.6f x*=%.9f c_form=%.7f c_num(1e-6,1e-8)=%.6f/%.6f'%(d,Bs,xs,c_form,vals[0],vals[1]))
