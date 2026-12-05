# -*- coding: utf-8 -*-
import sys, json, math
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r1870_ulaw_big.json',encoding='utf-8'))
def binlaw(d,u):
    p=(d-2)/(d-1)
    return math.comb(d-1,u)*p**u*(1-p)**(d-1-u)
def lsq(ks,ys,base):
    # ys = a*base(k) + b -> solve via 2x2 normal equations
    s1=sum(base(k) for k in ks); s2=sum(base(k)**2 for k in ks)
    t1=sum(ys); t2=sum(base(k)*y for k,y in zip(ks,ys))
    n=len(ks); det=n*s2-s1*s1
    a=(n*t2-s1*t1)/det; b=(t1*s2-s2*0-t2*s1)/det  # b=(t1*s2 - t2*s1)/(s2*n-s1^2)*? recompute below
    b=(s2*t1-s1*t2)/(n*s2-s1*s1)
    return a,b
out={}
for d in [3,4,5]:
    ks=[int(k) for k in sorted({int(x.split('_')[1]) for x in D if int(x.split('_')[0])==d})]
    print('===== d=%d'%d)
    A=[]
    for u in range(d):
        ys=[(float(D['%d_%d'%(d,k)][u])-binlaw(d,u))*k for k in ks]
        print('  u=%d dev*k at k=%s: %s'%(u,ks,' '.join('%+.5f'%y for y in ys)))
        # model dev*k = a + b/sqrt(k) ; dev = a/k + b/k^{3/2}
        a1,b1=lsq(ks,ys,lambda k:1/math.sqrt(k))
        a2,b2=lsq(ks,ys,lambda k:1.0/k)
        print('     fit a+b/sqrtk: a=%+.5f b=%+.5f | fit a+c/k: a=%+.5f c=%+.5f'%(a1,b1,a2,b2))
        A.append(a1)
    print('  A(d)=%s  sum=%+.5f'%([round(x,5) for x in A],sum(A)))
    out[d]=A
json.dump(out,open('logs/r1871_ulaw_fit.json','w'))
# implied 1/k coefficient of lambda^AB via R1664 formula (finite k approximation)
def gE(d,u,k):
    m=(d-2)*k; dm=d*m
    from math import comb
    tot=comb(dm,d)
    return 1.0 - comb(dm-u,d)/tot - (u*comb(dm-u,d-1)/tot if dm-u>=d-1 else 0.0)
for d in [3,4]:
    A=out[d]; kk=200
    tot=0.0
    for u in range(d):
        tot+=A[u]*gE(d,u,kk)
    km=k*d*(d-2)*k/ (1)  # placeholder
    print('d=%d  sum A_u g(u) at k=%d = %+.6e ; km=%d'%(d,kk,tot,200*d*((d-2)*200)))
    # lambda^AB(k) ~ (d-2)^2/2 + (1/k) * km * sum A_u g(u)... compute coefficient
    km=200*d*((d-2)*200)
    print('   => 1/k coefficient ~ %+.4f'%(km*tot))
