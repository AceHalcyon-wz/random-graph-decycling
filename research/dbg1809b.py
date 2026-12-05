# -*- coding: utf-8 -*-
import sys
sys.path.insert(0,'research'); sys.stdout.reconfigure(encoding='utf-8')
from math import lgamma, log, exp
src=open('research/r1803_exact_bign.py').read().split('jobs=')[0]
ns={}; exec(compile(src,'r1803','exec'),ns)
log_dfact=ns['log_dfact']
n,d=300,4; k=200; m=100
def mine(t,j):
    s1=d*(m-t); s3=d*(m-t); s2=d*t; s0=d*(n-2*m+t)
    Rj=s1+s2+s3-2*j
    if Rj>s0 or (s0-Rj)%2 or Rj<0 or j<0 or j>s1 or j>s3: return None
    return (lgamma(s1+1)-lgamma(j+1)-lgamma(s1-j+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s3-j+1)
            +lgamma(s0+1)-lgamma(s0-Rj+1)+log_dfact(s0-Rj))
print('--- t=0, individual terms ---')
for j in [200,210,220,230,250,300,350,396,397,398,399,400]:
    a=mine(0,j)
    print('j=%3d mine=%s'%(j,('%.6f'%a) if a is not None else None))
print()
# their per-j values
s1=d*m; s0=d*(n-2*m)
def theirs(t,j):
    s1=d*(m-t); s2=d*t; s3=s1; R=n-2*m+t; s0=d*R
    Rj=s1+s2+s3-2*j
    if Rj>s0 or (s0-Rj)%2: return None
    return (lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)
            +lgamma(s0+1)-lgamma(s0-Rj+1)+log_dfact(s0-Rj))
for j in [200,210,220,230,250,300,350,396,397,398,399,400]:
    a=theirs(0,j)
    print('j=%3d theirs=%s'%(j,('%.6f'%a) if a is not None else None))
