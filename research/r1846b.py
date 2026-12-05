# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
d=4
def Gp(z): return (d/2)*((1+z)/2)**(d-1)
def Gpp(z): return (d*(d-1)/4)*((1+z)/2)**(d-2)
Bs=1.0/(d-2); xs=Bs/Gp(Bs)
def solveB(x):
    lo,hi=0.0,Bs*0.999999999999
    # f(B)=xG'(B)-B, f(0)=x>0, f(B*)=xG'(B*)-B* = (x-x*)G'(B*)<0 for x<x*
    for _ in range(200):
        m=0.5*(lo+hi); f=x*Gp(m)-m
        if f>0: lo=m
        else: hi=m
    return 0.5*(lo+hi)
print('d=4 Bs=%.6f xs=%.9f x*Gpp(Bs)=%.12f'%(Bs,xs,xs*Gpp(Bs)))
for frac in (0.5,0.8,0.9,0.95,0.99,0.999,0.9999):
    x=xs*frac; B=solveB(x); phi=x*Gpp(B)
    print('x/x*=%.6f B=%.8f phi=%.10f 1-phi=%.3e'%(frac,B,phi,1-phi))
