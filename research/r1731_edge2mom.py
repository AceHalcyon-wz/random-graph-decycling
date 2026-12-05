
import sys,math
from math import comb,factorial,lgamma,log,exp
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
def dfact(m):
    assert m%2==1 and m>=1
    return factorial(m)//(2**((m-1)//2)*factorial((m-1)//2))
def p_noforb_exact(n,d,m):
    """P(no edge inside fixed m-set) = [all B stubs -> A] / total pairings"""
    N=d*n; s=d*m
    num=factorial(N-s)//0 if False else (factorial(N-s)//factorial(N-s-s))*dfact(N-2*s-1) if False else None
    # direct: injections of s stubs into (N-s) A-stubs, then pair remaining A stubs
    rem=N-2*s
    num=factorial(N-s)//factorial(N-s-s) if False else None
    # use falling factorial
    fall=1
    for i in range(s): fall*= (N-s-i)
    num=fall*dfact(rem-1) if rem>0 else fall
    den=dfact(N-1)
    return Fraction(num,den)
def p_noforb_closed(n,d,m):
    N=d*n; s=d*m; k=n-m
    assert N%2==0
    return Fraction(2**s*factorial(d*k)*factorial(N//2),(factorial(k)*factorial(N)))
def q3_exact(n,d,m,t):
    """P(no edge inside B and inside B'), |B|=|B'|=m, |B∩B'|=t
    groups: 0=R (n-2m+t), 1=B\\B' (m-t), 2=B∩B' (t), 3=B'\\B (m-t)
    allowed pairs: (0,*) and (1,3)."""
    N=d*n
    s0=d*(n-2*m+t); s1=d*(m-t); s2=d*t; s3=d*(m-t)
    assert s0+s1+s2+s3==N
    tot=0
    for j in range(0,min(s1,s3)+1):
        ways=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        R=s1+s2+s3-2*j
        if R>s0: continue
        inj=factorial(s0)//factorial(s0-R)
        rem=s0-R
        tail=dfact(rem-1) if rem>0 else 1
        tot+=ways*inj*tail
    return Fraction(tot,dfact(N-1))
n,d=12,4
m=4
print('p_noforb exact == closed?', p_noforb_exact(n,d,m)==p_noforb_closed(n,d,m), float(p_noforb_exact(n,d,m)), float(p_noforb_closed(n,d,m)))
for t in range(max(0,2*m-n),m+1):
    q=q3_exact(n,d,m,t)
    print('  n=12 t=%d  Q3=%.10e   p^2=%.10e  Q3/p^2=%.6f'%(t,float(q),float(p_noforb_closed(n,d,m))**2,float(q)/float(p_noforb_closed(n,d,m))**2))
def ratio_exact(n,d):
    k=d*n//(2*d-2); m=n-k; p=p_noforb_closed(n,d,m)
    EX=comb(n,m)*p; tot=Fraction(0)
    for t in range(max(0,2*m-n),m+1):
        nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        tot+=nt*q3_exact(n,d,m,t)
    return tot/EX**2
for n in (12,15,18):
    R=ratio_exact(n,4)
    print('d=4 n=%d exact ratio_e=%.8f'%(n,float(R)))
