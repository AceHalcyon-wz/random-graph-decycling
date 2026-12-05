# -*- coding: utf-8 -*-
import sys,math
sys.stdout.reconfigure(encoding='utf-8')
from math import lgamma,log,exp
def dbld(m):  # (2m-1)!!
    return exp(lgamma(2*m)-m*log(2)-lgamma(m))
# 估计标号 d-正则图个数 = pi * (dn-1)!! / (d!)^n , pi=e^{-(d^2-1)/4}
for (n,d) in [(4,3),(6,4),(8,3),(9,4),(12,4),(12,3)]:
    dn=n*d
    pi=exp(-(d*d-1)/4)
    N=pi*dbld(dn//2)/(math.factorial(d)**n)
    print((n,d),'est N=%.3g'%N)
print('35!!',dbld(18),'23!!',dbld(12))
import os
print('cpus',os.cpu_count())
