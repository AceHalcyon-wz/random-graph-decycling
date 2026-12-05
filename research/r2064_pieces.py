# -*- coding: utf-8 -*-
"""R1697: exact piece decomposition of E Y_l and the linear-cancellation identity."""
import sys, math, json
from math import log, exp, lgamma, sqrt
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def lnfact(x): return lgamma(x+1)
def ln_dbld_odd(x):  # ln((x-1)!!) for even x
    return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
def pieces(d,n,l):
    k=int(round(n*d/(2*d-2))); s=k-l; m=l*(d-2); w=d*(d-1)
    zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
    L=lnfact((d-2)*k)-ln_dbld_odd(d*n)
    t1=lnC(n,l); t2=lnfact(l-1)-log(2.0); t3=lnC(n-l,s); t4=lnfact(s); t5=l*log(w)
    lnE=ln_E(k,d,n,l)
    lnSig=lnE-(t1+t2+L+t3+t4+t5)
    return dict(k=k,s=s,m=m,w=w,zinf=zinf,L=L,t1=t1,t2=t2,t3=t3,t4=t4,t5=t5,lnE=lnE,lnSig=lnSig)
print('(a) identity check: ln w + (d-2)ln a0 + ln zinf = 0')
for d in range(3,13):
    w=d*(d-1); a0=(d-1.0)/(d-2); zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
    print('  d=%2d  %.3e'%(d,log(w)+(d-2)*log(a0)+log(zinf)))
print()
print('(b) piece table d=4 n=1440 (k=960): each piece and total')
P=[pieces(4,1440,l) for l in (3,10,30,60,100,150,200,300,400,500,600)]
for p in P:
    print('  l=%3d lnE=%9.3f  t1=%8.2f t2=%8.2f t3=%8.2f t4=%9.2f t5=%8.2f lnSig=%10.3f'%(
        int(round(p['m']/2)) if p['m']%2==0 else -1, p['lnE'],p['t1'],p['t2'],p['t3'],p['t4'],p['t5'],p['lnSig']))
span=lambda key:[q[key] for q in P]
print('  spans: t1 %.1f t2 %.1f t3 %.1f t4 %.1f t5 %.1f lnSig %.1f -> lnE span %.2f'%(
    span('t1')[-1]-span('t1')[0],span('t2')[-1]-span('t2')[0],span('t3')[-1]-span('t3')[0],
    span('t4')[-1]-span('t4')[0],span('t5')[-1]-span('t5')[0],span('lnSig')[-1]-span('lnSig')[0],span('lnE')[-1]-span('lnE')[0]))
print()
print('(c) curvature fits: lnEY_l - lnEY_3 = p*ln(l/3) - a*(l^2-9)/n  (+ q*l/n)')
def fit_curv(d,n,ls):
    base=ln_E(int(round(n*d/(2*d-2))),d,n,3)
    A=[];b=[]
    for l in ls:
        y=ln_E(int(round(n*d/(2*d-2))),d,n,l)-base
        A.append([log(l/3.0),-(l*l-9.0)/n]); b.append(y)
    m=len(A); M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(2)] for i in range(2)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(2)]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    sol=[(v[0]*M[1][1]-M[0][1]*v[1])/det,(M[0][0]*v[1]-v[0]*M[1][0])/det]
    res=[b[k]-(sol[0]*A[k][0]+sol[1]*A[k][1]) for k in range(m)]
    return sol[0],sol[1],sqrt(sum(r*r for r in res)/m)
for d,n in ((4,1440),(4,2880),(3,800),(5,800),(6,800)):
    k=int(round(n*d/(2*d-2)))
    ls=[l for l in (5,10,20,30,50,80,120,180,260,360,500,700) if l<k//2]
    p,a,rms=fit_curv(d,n,ls)
    print('  d=%d n=%d: p=%+.4f a=%.4f rms=%.4f  (width sqrt(n/a)=%.2f sqrt n)'%(d,n,p,a,rms,1.0/sqrt(a)))
