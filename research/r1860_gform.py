# -*- coding: utf-8 -*-
import sys, math
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')

def g(j):
    r=Fraction(1)
    for i in range(1,j+1): r*=Fraction(3*i,4*i-1)
    return r

def law(k):
    W=[Fraction(0)]*3; tot=Fraction(0)
    for j in range(0,k//2+1):
        n1=j; n2=k-2*j; n3=j
        mult=Fraction(math.factorial(k), math.factorial(n1)*math.factorial(n2)*math.factorial(n3))
        w=mult*Fraction(3**(k-j))*g(j)
        tot+=w
        W[0]+=w*Fraction(n3,k)   # u=0 <=> q=3
        W[1]+=w*Fraction(n2,k)   # u=1 <=> q=2
        W[2]+=w*Fraction(n1,k)   # u=2 <=> q=1
    return [x/tot for x in W]

print('k | P(u=0) exact | (k-1)/(4k-3) | match | P(u=1) exact | (2k-1)/(4k-3) | match')
ok=True
for k in range(3,61):
    P=law(k)
    a=Fraction(k-1,4*k-3); b=Fraction(2*k-1,4*k-3)
    m0 = (P[0]==a); m1=(P[1]==b); m2=(P[2]==a)
    ok = ok and m0 and m1 and m2
    if k<=8 or k in (10,20,40,60):
        print(k, float(P[0]), float(a), m0, float(P[1]), float(b), m1, float(P[2]), m2)
print('ALL EXACT for k=3..60:', ok)
