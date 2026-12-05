
import sys, math
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
from math import factorial
def counts_Q(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=d*(m-t); s0=d*R
    tot=0
    for j in range(0,min(s1,s3)+1):
        Rj=s1+s2+s3-2*j
        if Rj>s0 or (s0-Rj)%2: continue
        c=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        c*= factorial(s0)//factorial(s0-Rj)
        c*= odddfact(s0-Rj+1) if s0-Rj>0 else 1
        tot+=c
    return tot
def ratio_raw(n,d):
    k=2*n//3; m=n-k; N=d*n
    D=odddfact(N+1)   # (N-1)!! for even N
    tot=0
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        Nt=math.comb(n,m)*math.comb(m,t)*math.comb(n-m,m-t)
        tot += Nt*counts_Q(n,d,m,t)
    EX2=Fraction(tot,D); 
    # EX
    k=2*n//3; m=n-k
    EX=Fraction(math.comb(n,m)* (factorial(d*k)//factorial(d*k-d*m))* (odddfact(d*k-d*m+1) if d*k-d*m>0 else 1), D)
    return float(EX2/(EX*EX)), float(EX2), float(EX)
for d in (4,):
    for n in (12,15,18):
        r,ex2,ex=ratio_raw(n,d)
        print('n=%d d=%d exact ratio_raw=%.6f  E[X^2]=%.4f E[X]=%.4f'%(n,d,r,ex2,ex))
