
import sys,math,time
from math import comb,factorial
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
def dfact(m):
    assert m%2==1 and m>=1
    return factorial(m)//(2**((m-1)//2)*factorial((m-1)//2))
def p_closed(n,d,m):
    N=d*n; s=d*m; k=n-m
    return Fraction(2**s*factorial(d*k)*factorial(N//2),(factorial(k)*factorial(N)))
def q3(n,d,m,t):
    N=d*n
    s0=d*(n-2*m+t); s1=d*(m-t); s2=d*t; s3=s1
    tot=0
    for j in range(0,min(s1,s3)+1):
        R=s1+s2+s3-2*j
        if R>s0: continue
        ways=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        inj=factorial(s0)//factorial(s0-R)
        rem=s0-R
        tail=dfact(rem-1) if rem>0 else 1
        tot+=ways*inj*tail
    return Fraction(tot,dfact(N-1))
def ratio_exact(n,d):
    k=d*n//(2*d-2); m=n-k; p=p_closed(n,d,m)
    EX=comb(n,m)*p; tot=Fraction(0)
    for t in range(max(0,2*m-n),m+1):
        nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        if nt: tot+=nt*q3(n,d,m,t)
    return tot/EX**2
t0=time.time()
for n in (21,24,27,30):
    R=ratio_exact(n,4)
    print('d=4 n=%2d  exact CM ratio_e = %.8f   (%.1fs)'%(n,float(R),time.time()-t0)); t0=time.time()
