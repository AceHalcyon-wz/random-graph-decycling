# -*- coding: utf-8 -*-
from fractions import Fraction
from math import comb, factorial
d=4; L=3; N=8
tau=[Fraction(0)]*N
def mul(a,b,N):
    q=[Fraction(0)]*N
    for i,x in enumerate(a):
        if not x: continue
        for j,y in enumerate(b):
            if i+j<N: q[i+j]+=x*y
    return q
for it in range(300):
    p=[Fraction(1)]+[Fraction(0)]*(N-1)
    for _ in range(d-1):
        p=mul(p,[Fraction(1),Fraction(1)],N)
    new=[Fraction(0)]*N
    for i in range(N-1):
        new[i+1]=d*p[i]
    if new==tau: break
    tau=new
print('tau:', [str(t) for t in tau[:7]])
cs=[12*comb(2,a) for a in range(3)]
def compose(coe,tser,N):
    res=[Fraction(0)]*N; pw=[Fraction(1)]+[Fraction(0)]*(N-1)
    for a,c in enumerate(coe):
        if c:
            for i in range(N): res[i]+=c*pw[i]
        pw=mul(pw,tser,N)
    return res
F=compose(cs,tau,N)
Phi=[Fraction(1)]+[Fraction(0)]*(N-1)
for _ in range(L): Phi=mul(Phi,F,N)
print('[z^5]Phi^3 =',Phi[5], float(Phi[5]))
s=5
p=[1]
for _ in range(L):
    q=[0]*(len(p)+len(cs)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(cs): q[i+j]+=a*b
    p=q
print('poly in t:',p)
tot=0.0
for a,c in enumerate(p):
    if c and a>0 and 0<=s-a<=(d-1)*s:
        val=c*(a/s)*d**s*comb((d-1)*s,s-a)
        print(' a=%d c=%d term=%.6g'%(a,c,val)); tot+=val
print('Lagrange sum=',tot)
print('Z_T(n=12)=',comb(9,5)*factorial(5)*Phi[5])
