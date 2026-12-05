# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
src=open('research/r1868_lagrange.py',encoding='utf-8').read().split('for d in [3,4]:')[0]
src=src.replace('from fractions import Fraction as Fr','Fr=float\nfrom math import comb as _c\nclass _K:\n  pass')
# simpler: reimplement with floats by replacing Fr(x) semantics
exec(src, globals()) if False else None
# float reimplementation
from math import comb, gamma
def binom_series_f(alpha,n,scale=1.0):
    out=[];c=1.0
    for j in range(n+1):
        out.append(c*scale**j)
        c=c*(alpha-j)/(j+1)
    return out
def yp_add(a,b): return tuple(x+y for x,y in zip(a,b))
def yp_mul(a,b,dm):
    out=[0.0]*(dm+1)
    for i,ai in enumerate(a):
        if ai==0: continue
        for j,bj in enumerate(b):
            if bj and i+j<=dm: out[i+j]+=ai*bj
    return tuple(out)
def yp_scale(a,c): return tuple(x*c for x in a)
def poly_mul_y(a,b,dm):
    n=len(a)+len(b)-1; out=[None]*n
    for i,ai in enumerate(a):
        if ai is None: continue
        for j,bj in enumerate(b):
            if bj is None: continue
            t=yp_mul(ai,bj,dm)
            out[i+j]=t if out[i+j] is None else yp_add(out[i+j],t)
    return out
def trim(a,n):
    a=a[:n+1]
    while len(a)<n+1: a.append(None)
    return a
def constp(c,dm):
    p=[0.0]*(dm+1); p[0]=c; return tuple(p)
def ypow_pow(m,dm):
    arr=[]
    for j in range(m+1):
        p=[0.0]*(dm+1); p[m-j]=float(comb(m,j)); arr.append(tuple(p))
    return arr
def ulaw_float(d,k):
    dm=d; n=k
    p2=binom_series_f((5-2*d)/2.0,n); p3=binom_series_f(-1.5,n,-(d-2))
    p2b=binom_series_f((3-2*d)/2.0,n); p3b=binom_series_f(-2.5,n,-(d-2))
    pF=binom_series_f(0.5,n); pF2=binom_series_f(-0.5,n,-(d-2))
    def build(YBmesh):
        A=[None]*(n+1)
        for j,t in enumerate(YBmesh):
            if j<=n: A[j]=t
        Bp=[constp(c,dm) if c!=0 else None for c in p2]
        Cp=[constp(c,dm) if c!=0 else None for c in p3]
        A=poly_mul_y(trim(A,n),trim(Bp,n),dm); A=poly_mul_y(A,trim(Cp,n),dm)
        return A
    A1=build(ypow_pow(d-2,dm))
    H1=trim([None]+[None if a is None else yp_scale(a,d-1) for a in A1],n)
    def build2(YBmesh,p2x,p3x,coef):
        A=[None]*(n+1)
        for j,t in enumerate(YBmesh):
            if j<=n: A[j]=t
        Bp=[constp(c,dm) if c!=0 else None for c in p2x]
        Cp=[constp(c,dm) if c!=0 else None for c in p3x]
        A=poly_mul_y(trim(A,n),trim(Bp,n),dm); A=poly_mul_y(A,trim(Cp,n),dm)
        return [None,None]+[None if a is None else yp_scale(a,coef) for a in A]
    H2=trim(build2(ypow_pow(d-1,dm),p2b,p3b,float((d-1)*(d-2))),n)
    # careful: build2 used p2/p3 of first; redo inline
    A2=[None]*(n+1)
    for j,t in enumerate(ypow_pow(d-1,dm)):
        if j<=n: A2[j]=t
    Bp2=[constp(c,dm) if c!=0 else None for c in p2b]
    Cp2=[constp(c,dm) if c!=0 else None for c in p3b]
    A2=poly_mul_y(trim(A2,n),trim(Bp2,n),dm); A2=poly_mul_y(A2,trim(Cp2,n),dm)
    H2=trim([None,None]+[None if a is None else yp_scale(a,float((d-1)*(d-2))) for a in A2],n)
    HF=poly_mul_y(trim([constp(c,dm) if c!=0 else None for c in pF],n),trim([constp(c,dm) if c!=0 else None for c in pF2],n),dm)
    def deriv(P):
        out=[None]*max(n+1,len(P))
        for i in range(1,len(P)):
            if P[i] is None: continue
            out[i-1]=yp_scale(P[i],float(i))
        return trim(out,n)
    Phik=[constp((d/2.0**d)**k*comb(k*(d-1),j),dm) if comb(k*(d-1),j)!=0 else None for j in range(n+1)]
    def coef(Hp):
        idx=k-1; s=None
        for i in range(0,min(idx,len(Hp)-1)+1):
            if Hp[i] is None: continue
            if idx-i<0 or idx-i>=len(Phik) or Phik[idx-i] is None: continue
            t=yp_mul(Hp[i],Phik[idx-i],dm)
            s=t if s is None else yp_add(s,t)
        return s if s is not None else tuple([0.0]*(dm+1))
    c1=coef(deriv(H1)); c2=coef(deriv(H2)); cF=coef(deriv(HF))
    Fm=yp_scale(yp_add(c1,c2),0.5/k); Fk=yp_scale(cF,1.0/k); Fks=sum(Fk)
    return [Fm[u]/(k*Fks) for u in range(dm+1)]
def binlaw(d,u):
    p=(d-2)/(d-1); q=1/(d-1)
    return comb(d-1,u)*p**u*q**(d-1-u)
res={}
for d in [3,4,5]:
    print('===== d=%d ====='%d)
    ks=[10,12,16,20,24,30,40,50,60]
    P={}
    for k in ks:
        law=ulaw_float(d,k); P[k]=law
        print(' k=%2d P=%s'%(k,' '.join('%.7f'%v for v in law)))
    bl=[binlaw(d,u) for u in range(d+1)]
    print(' Bin =  %s'%(' '.join('%.7f'%v for v in bl)))
    for u in range(d+1):
        y1=[(P[k][u]-bl[u]) for k in ks]
        print('  u=%d  dev*sqrtk=%s'%(u,' '.join('%+.4f'%(y*math.sqrt(k)) for y,k in zip(y1,ks))))
        print('        dev*k    =%s'%(' '.join('%+.4f'%(y*k) for y,k in zip(y1,ks))))
    res[d]={str(k):P[k] for k in ks}
json.dump(res,open('logs/r1869_ulaw_big.json','w'))
