
import sys, math
from fractions import Fraction
from math import factorial
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m):
    return odddfact(m-1) if m>0 else 1
def counts_Q(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=d*(m-t); s0=d*R
    tot=0
    for j in range(0,min(s1,s3)+1):
        Rj=s1+s2+s3-2*j
        if Rj>s0 or (s0-Rj)%2: continue
        c=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        c*= factorial(s0)//factorial(s0-Rj)
        c*= dfact(s0-Rj)
        tot+=c
    return tot
def exacts(n,d):
    k=2*n//3; m=n-k; N=d*n
    D=dfact(N)
    EX2=Fraction(0)
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        Nt=math.comb(n,m)*math.comb(m,t)*math.comb(n-m,m-t)
        EX2 += Nt*counts_Q(n,d,m,t)
    EX2=EX2/D
    EX=Fraction(math.comb(n,m)* (factorial(d*k)//factorial(d*k-d*m)) * dfact(d*k-d*m), D)
    return float(EX2/(EX*EX)), float(EX2), float(EX)
for n in (12,15,18,21,24,27,30):
    r,ex2,ex=exacts(n,4)
    print('n=%d d=4 exact ratio_raw=%.6f  E[X^2]=%.4f E[X]=%.4f'%(n,r,ex2,ex))
