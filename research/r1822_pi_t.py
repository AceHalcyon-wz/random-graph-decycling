# -*- coding: utf-8 -*-
import sys
from math import factorial, comb
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m): return odddfact(m-1) if m>0 else 1
def two_counts(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=d*(m-t); s0=d*R
    out=[]
    for j in range(0,min(s1,s3)+1):
        Rj=s1+s2+s3-2*j
        if Rj>s0 or (s0-Rj)%2: continue
        c=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        c*= factorial(s0)//factorial(s0-Rj)
        c*= dfact(s0-Rj)
        out.append((j,c))
    return out
n=30; d=4; m=n//3
tot=0; ws=[]
for t in range(0,m+1):
    R=n-2*m+t
    Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
    Q=sum(c for j,c in two_counts(n,d,m,t))
    ws.append((t,Nt*Q)); tot+=Nt*Q
print('n=%d m=%d'%(n,m))
s=0; mean=0
for t,w in ws:
    p=w/tot; s+=p; mean+=p*t
    print(' t=%2d  pi=%.5f  cum=%.5f'%(t,p,s))
print('mean t = %.4f  (t/n=%.4f)'%(mean,mean/n))
