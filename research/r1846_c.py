# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def G(d,z): return ((1+z)/2)**d
def Gp(d,z): return (d/2)*((1+z)/2)**(d-1)
def Gpp(d,z): return (d*(d-1)/4)*((1+z)/2)**(d-2)
def Gppp(d,z): return (d*(d-1)*(d-2)/8)*((1+z)/2)**(d-3)
def Bstar(d): return 1.0/(d-2)
def solveB(d,x):
    B=x
    for _ in range(200):
        f=x*Gp(d,B)-B
        fp=x*Gpp(d,B)-1.0
        B-=f/fp
        if abs(f)<1e-18: break
    return B
def phix(d,x):
    B=solveB(d,x); return x*Gpp(d,B)
for d in (3,4,5,6):
    Bs=Bstar(d); xs=Bs/Gp(d,Bs)
    print('d=%d B*=%.6f x*=%.9f phi(x*)=%.12f'%(d,Bs,xs,phix(d,xs*(1-1e-14))))
    # phi'(B*) and x'' 
    phiB=(Bs*Gppp(d,Bs)+Gpp(d,Bs))/Gp(d,Bs)-Bs*Gpp(d,Bs)**2/Gp(d,Bs)**2
    x2=(2*Gpp(d,Bs)/Gp(d,Bs)**2) - (Bs*(Gppp(d,Bs)*Gp(d,Bs)-2*Gpp(d,Bs)**2)/Gp(d,Bs)**3)
    # dx/dB = 1/Gp - B Gpp/Gp^2 ; d2x/dB2 = -Gpp/Gp^2 - (Gpp/Gp^2 + B(Gppp/Gp^2 - 2Gpp^2/Gp^3))
    x2b=-2*Gpp(d,Bs)/Gp(d,Bs)**2 - Bs*(Gppp(d,Bs)*Gp(d,Bs)**2-2*Gpp(d,Bs)**2*Gp(d,Bs))/Gp(d,Bs)**4
    for eps in (1e-4,1e-6,1e-8,1e-10):
        x=xs*(1-eps); c=(1.0-phix(d,x))/math.sqrt(eps)
        print('   eps=%.0e c=%.8f'%(eps,c))
    g=math.gamma(0.25)/math.gamma(0.75)
    c=1.0
    # numeric c limit
    eps=1e-10; cnum=(1.0-phix(d,xs*(1-eps)))/math.sqrt(eps)
    print('   c_num=%.8f  Gamma ratio=%.6f  pred_coef(P\'=1)=%.5f'%(cnum,g,cnum*g))
