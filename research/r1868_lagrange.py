# -*- coding: utf-8 -*-
import sys, math, json
from fractions import Fraction as Fr
sys.stdout.reconfigure(encoding='utf-8')
# y-polynomials: tuple of length d+1 of Fractions (index u)
def yp_add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def yp_mul(a,b,dmax):
    out=[Fr(0)]*(dmax+1)
    for i,ai in enumerate(a):
        if ai==0: continue
        for j,bj in enumerate(b):
            if bj and i+j<=dmax: out[i+j]+=ai*bj
    return tuple(out)
def yp_scale(a,c): return tuple(x*c for x in a)
def binom_series(alpha, n, typ=Fr):
    # coefficients of (1+z)^alpha to order n
    out=[]; c=typ(1)
    for j in range(n+1):
        out.append(c)
        c=c*(typ(alpha)-typ(j))/typ(j+1)
    return out
def binom_series_scaled(alpha, n, scale, typ=Fr):
    # coefficients of (1+scale*z)^alpha
    out=[]; c=typ(1)
    for j in range(n+1):
        out.append(c*typ(scale)**j)
        c=c*(typ(alpha)-typ(j))/typ(j+1)
    return out
def poly_mul_y(a,b,dmax):
    # a,b: lists (index B-degree) of y-polys; returns list
    n=len(a)+len(b)-1
    out=[None]*n
    for i,ai in enumerate(a):
        if ai is None: continue
        for j,bj in enumerate(b):
            if bj is None: continue
            t=yp_mul(ai,bj,dmax)
            out[i+j]=t if out[i+j] is None else yp_add(out[i+j],t)
    return out
def poly_trim(a,n):
    a=a[:n+1]
    while len(a)<n+1: a.append(None)
    return a
def ypow_const(c,dmax):  # constant polynomial c (in y^0)
    p=[Fr(0)]*(dmax+1); p[0]=Fr(c); return tuple(p)
def ypow_y(c,dmax):  # c*y
    p=[Fr(0)]*(dmax+1); p[1]=Fr(c); return tuple(p)
def extract(d,k,typ=Fr,verbose=False):
    dmax=d
    n=k  # need coeff up to k-1 after derivative
    # powers as sequences in B
    p2=binom_series(Fr(5-2*d,2), n, typ)      # (1+B)^{(5-2d)/2}
    p3=binom_series_scaled(Fr(-3,2), n, Fr(-(d-2)), typ)
    p2b=binom_series(Fr(3-2*d,2), n, typ)     # (1+B)^{(3-2d)/2} for H2
    p3b=binom_series_scaled(Fr(-5,2), n, Fr(-(d-2)), typ)
    pF=binom_series(Fr(1,2), n, typ)          # (1+B)^{1/2}
    pF2=binom_series_scaled(Fr(-1,2), n, Fr(-(d-2)), typ)
    # build H1(B,y) = (d-1) B (y+B)^{d-2} * p2 * p3
    # (y+B)^{d-2} = sum_j C(d-2,j) y^{d-2-j} B^j
    def yplusB_pow(m,dmax):
        arr=[]
        for j in range(m+1):
            c=math.comb(m,j)
            p=[Fr(0)]*(dmax+1)
            p[m-j]=Fr(c)   # y^{m-j}
            arr.append(tuple(p))
        return arr  # arr[j] = coefficient poly for B^j
    YB1=yplusB_pow(d-2,dmax)
    YB2=yplusB_pow(d-1,dmax)
    # H1 = (d-1)*[B] * YB1 * p2 * p3  (as poly in B with y-poly coeffs)
    H1=[None]*(n+2)
    # first compute A1 = YB1 (*) p2 (*) p3
    def poly_mul_scalar_list(A,sc):
        return [(None if a is None else yp_scale(a,sc)) for a in A]
    # A = YB1 as poly in B
    A=[None]*(n+1)
    for j,t in enumerate(YB1):
        if j<=n: A[j]=t
    Bp=[ (ypow_const(c,dmax) if c!=0 else None) for c in p2]
    Cp=[ (ypow_const(c,dmax) if c!=0 else None) for c in p3]
    A=poly_mul_y(poly_trim(A,n),poly_trim(Bp,n),dmax)
    A=poly_mul_y(A,poly_trim(Cp,n),dmax)
    # multiply by (d-1) B
    H1=[None]+[(None if a is None else yp_scale(a,Fr(d-1))) for a in A]
    H1=poly_trim(H1,n)
    # H2 = (d-1)(d-2) B^2 (y+B)^{d-1} p2b p3b
    A2=[None]*(n+1)
    for j,t in enumerate(YB2):
        if j<=n: A2[j]=t
    Bp2=[ (ypow_const(c,dmax) if c!=0 else None) for c in p2b]
    Cp2=[ (ypow_const(c,dmax) if c!=0 else None) for c in p3b]
    A2=poly_mul_y(poly_trim(A2,n),poly_trim(Bp2,n),dmax)
    A2=poly_mul_y(A2,poly_trim(Cp2,n),dmax)
    H2=[None,None]+[(None if a is None else yp_scale(a,Fr((d-1)*(d-2)))) for a in A2]
    H2=poly_trim(H2,n)
    # HF = ((1+B)/(1-(d-2)B))^{1/2} = pF * pF2
    HF=poly_mul_y(poly_trim([(ypow_const(c,dmax) if c!=0 else None) for c in pF],n),
                  poly_trim([(ypow_const(c,dmax) if c!=0 else None) for c in pF2],n),dmax)
    # derivative of H1,H2,HF
    def deriv(P):
        out=[None]*max(n+1,len(P))
        for i in range(1,len(P)):
            if P[i] is None: continue
            out[i-1]=yp_scale(P[i],Fr(i))
        return poly_trim(out,n)
    # Phi^k = (d/2^d)^k (1+B)^{k(d-1)}: need coeffs up to n
    Phik=[ ypow_const(Fr(d,2**d)**k*math.comb(k*(d-1),j),dmax) if math.comb(k*(d-1),j)!=0 else None for j in range(n+1)]
    # coeff extraction: [B^{k-1}] H' * Phik
    def coef(Hp):
        idx=k-1
        s=None
        for i in range(0,min(idx,len(Hp)-1)+1):
            if Hp[i] is None: continue
            if idx-i<0 or idx-i>=len(Phik) or Phik[idx-i] is None: continue
            t=yp_mul(Hp[i],Phik[idx-i],dmax)
            s=t if s is None else yp_add(s,t)
        return s if s is not None else tuple([Fr(0)]*(dmax+1))
    c1=coef(deriv(H1)); c2=coef(deriv(H2)); cF=coef(deriv(HF))
    inv_k=Fr(1,k)
    Fm=yp_scale(yp_add(c1,c2),inv_k*Fr(1,2))
    Fk=yp_scale(cF,inv_k)
    Fks=sum(Fk)
    law=[ (Fm[u]/(Fr(k)*Fks)) for u in range(dmax+1)]
    return law,Fks
for d in [3,4]:
    for k in [4,6,8]:
        law,Fk=extract(d,k)
        print('d=%d k=%d law=%s'%(d,k,[ (v) for v in law]))